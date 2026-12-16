from ensemble_analyzer._managers.calculation_config import CalculationConfig
from ensemble_analyzer._logger.logger import Logger

from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.protocol.protocol import Protocol

from ensemble_analyzer.constants import EV_TO_EH, regex_parsing
from ensemble_analyzer._parser_parameter import get_conf_parameters
from ensemble_analyzer.calculators.base import ML_CALCULATORS
from ensemble_analyzer.conformer.energy_data import EnergyRecord, compute_rotational_constants, copy_thermochemical_corrections
from ensemble_analyzer.mode_analysis import NormalModeAnalyzer

import os
import shutil
from pathlib import Path
import time
import numpy as np


class CalculationExecutor:

    def __init__(self, config: CalculationConfig, logger: Logger) -> None:
        self.config = config
        self.logger = logger
        # Why the last calculation of a conformer failed, for its log line
        self.failure_reason: dict = {}

    # ------------------------------------------------------------------
    # Public entry point
    # ------------------------------------------------------------------

    def execute(
        self,
        idx: int,
        conf: Conformer,
        protocol: Protocol,
        cpu: int | None = None,
    ) -> bool:
        per_job_cpu = cpu if cpu is not None else self.config.cpu
        need_retry = False
        new_geom: np.ndarray | None = None

        for attempt in range(2):
            if attempt > 0:
                conf.energies.data.pop(str(protocol.number), None)
                conf.last_geometry = new_geom.copy()

            if not self._run_single(
                idx, conf, protocol, per_job_cpu, attempt,
            ):
                return False

            self._log_imaginary_localization(conf, protocol)

            if protocol.opt and protocol.freq:
                need_retry, new_geom = self._check_imaginary_and_displace(
                    conf, protocol,
                )
                if need_retry:
                    continue
            break

        if need_retry:
            self.logger.warning(
                f"Conf {conf.number} still has problematic imaginary "
                f"frequencies after displacement – deactivating"
            )
            conf.active = False

        return True

    # ------------------------------------------------------------------
    # Single calculation run (ML or QM)
    # ------------------------------------------------------------------

    def _run_single(
        self,
        idx: int,
        conf: Conformer,
        protocol: Protocol,
        cpu: int,
        attempt: int,
    ) -> bool:
        if attempt == 0:
            self.logger.calculation_start(
                conformer_id=conf.number,
                protocol_number=protocol.number,
                count=idx,
            )
        else:
            self.logger.info(
                f"  Retry – displaced geometry for Conf {conf.number}"
            )

        is_ml = protocol.calculator.lower() in ML_CALCULATORS
        (Path(conf.folder) / f"protocol_{protocol.number}").mkdir(parents=True, exist_ok=True)
        for var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
            os.environ[var] = str(cpu)

        if isinstance(getattr(protocol, "qe", None), dict):
            # QE-g-xTB: N+1 / N-1 doublets, excited states from orbital energies
            from ensemble_analyzer._managers.qe_runner import QERunner
            return QERunner(self).run(conf, protocol, cpu)

        from ensemble_analyzer.protocol.deltascf import is_spectrum
        if is_spectrum(protocol):
            # ΔSCF + nroots: absorption spectrum from ORCA AutoDeltaSCF (ORCA >= 7)
            from ensemble_analyzer._managers.autodscf_runner import AutoDeltaSCFRunner
            return AutoDeltaSCFRunner(self).run(conf, protocol, cpu)

        if getattr(protocol, "deltascf", None) and (not is_ml or protocol.calculator.lower() == "gxtb"):
            # ΔSCF: reference, convergence ladder, checks and spin purification
            from ensemble_analyzer._managers.deltascf_runner import DeltaSCFRunner
            return DeltaSCFRunner(self).run(conf, protocol, cpu)

        calc_kwargs = {}
        retry_note: list = []
        if is_ml:
            calc_kwargs = dict(
                temperature=self.config.temperature,
                linear=self.config.linear,
                cut_off=self.config.cut_off,
                alpha=self.config.alpha,
                P=self.config.P,
                on_retry=retry_note.append,
            )

        # ML optimisations run inside get_calculator: time them too
        start_time = time.perf_counter()
        try:
            # ML calculators run the whole optimisation here: a failure (e.g.
            # FixInternals not converging) must deactivate only this conformer.
            calc, label = protocol.get_calculator(cpu=cpu, conf=conf, **calc_kwargs)
            atoms = conf.get_ase_atoms(calc)
        except Exception as e:
            # reported on the conformer's ✗ line and in the step warnings
            self.logger.debug(f"Conf {conf.number} | protocol {protocol.number}: {e}")
            self.failure_reason[conf.number] = f"{type(e).__name__}: {e}"
            return False

        energy = None

        with self.logger.track_operation(
            "Single calculation",
            conformer_id=conf.number,
            protocol_number=protocol.number,
        ):
            try:
                if is_ml:
                    if str(protocol.number) not in conf.energies:
                        energy = atoms.get_potential_energy() * EV_TO_EH
                else:
                    try:
                        calc.write_inputfiles(atoms, ['energy'])
                    except AttributeError:
                        calc.write_input(atoms, properties=['energy'])
                    try:
                        calc.template.execute(calc.directory, calc.profile)
                    except AttributeError:
                        calc.execute()
            except Exception as e:
                self.logger.debug(e)
                self.failure_reason[conf.number] = f"{type(e).__name__}: {e}"
                return False

        elapsed = time.perf_counter() - start_time

        if is_ml:
            return self._finalize_ml(conf, protocol, atoms, energy, elapsed,
                                     attempt, note="; ".join(retry_note) or None)
        return self._finalize_qm(conf, protocol, calc, label, elapsed)

    # ------------------------------------------------------------------
    # ML finalisation
    # ------------------------------------------------------------------

    def _finalize_ml(
        self, conf, protocol, atoms, energy, elapsed, attempt, note=None,
    ) -> bool:
        if str(protocol.number) not in conf.energies:
            conf.energies.add(
                str(protocol.number),
                EnergyRecord(E=energy, time=elapsed, calculator=protocol.calculator),
            )
            compute_rotational_constants(conf, str(protocol.number))
            try:
                dipole = atoms.get_dipole_moment()
            except Exception:
                dipole = None
            m_vec = np.asarray(dipole) if dipole is not None else np.array([1, 1, 1])
            conf.energies.set(str(protocol.number), "m_vec", m_vec)
            conf.energies.set(str(protocol.number), "m",
                              float(np.linalg.norm(m_vec)))
            copy_thermochemical_corrections(conf, protocol.number)
        else:
            elapsed = conf.energies[str(protocol.number)].time or 0

        data = conf.energies[str(protocol.number)]
        if attempt == 0:
            self.logger.calculation_success(
                conformer_id=conf.number,
                protocol_number=protocol.number,
                energy=data.E, gibbs=data.G,
                frequencies=data.Freq,
                elapsed_time=elapsed,
                note=note,
            )
        if note:
            self.logger.note("ml_retry", conf.number)
        return True

    # ------------------------------------------------------------------
    # QM finalisation
    # ------------------------------------------------------------------

    def _finalize_qm(self, conf, protocol, calc, label, elapsed) -> bool:
        calc_name = protocol.calculator.lower()
        ext = regex_parsing[calc_name]["ext"]
        output_file = (
            Path.cwd() / conf.folder / f"protocol_{protocol.number}" /
            f'{conf.number}_p{protocol.number}_{label}.{ext}'
        )

        try:
            src = Path(calc.directory).resolve() / calc.template.outputname
        except AttributeError:
            pass
        else:
            if src.exists() and src != output_file:
                shutil.move(src, output_file)

        success = get_conf_parameters(
            conf=conf,
            number=protocol.number,
            output=output_file,
            p=protocol,
            time=elapsed,
            temp=self.config.temperature,
            log=self.logger,
            linear=self.config.linear,
            cut_off=self.config.cut_off,
            alpha=self.config.alpha,
            P=self.config.P,
        )

        if not success:
            self.failure_reason.setdefault(conf.number, "abnormal termination or output not parsed")
        if success:
            data = conf.energies[str(protocol.number)]
            self.logger.calculation_success(
                conformer_id=conf.number,
                protocol_number=protocol.number,
                energy=data.E, gibbs=data.G,
                frequencies=data.Freq,
                elapsed_time=elapsed,
            )
        return success

    # ------------------------------------------------------------------
    # Imaginary frequency validation + displacement
    # ------------------------------------------------------------------

    @staticmethod
    def _imag_setup(conf: Conformer, protocol: Protocol):
        """(freqs, negative-mode indices, analyzer) of the step, or None
        when it has no frequencies / normal modes."""
        if str(protocol.number) not in conf.energies:
            return None
        data = conf.energies[str(protocol.number)]
        freqs, modes = data.Freq, data.NormalModes
        if not isinstance(freqs, np.ndarray) or freqs.size == 0:
            return None
        if not isinstance(modes, np.ndarray) or modes.shape[0] == 0:
            return None
        analyzer = NormalModeAnalyzer(
            normal_modes=modes, geom=conf.last_geometry, atoms=conf.atoms,
        )
        return freqs, np.where(freqs < 0)[0], analyzer

    def _check_imaginary_and_displace(
        self,
        conf: Conformer,
        protocol: Protocol,
    ) -> tuple[bool, np.ndarray | None]:
        setup = self._imag_setup(conf, protocol)
        if setup is None:
            return False, None
        freqs, neg_idx, analyzer = setup
        threshold = abs(protocol.neg_freq_threshold)
        if len(neg_idx) == 0:
            if protocol.ts:
                self.logger.warning(
                    f"Conf {conf.number}: TS with 0 imaginary frequencies – "
                    f"deactivating"
                )
                conf.active = False
            return False, None

        significant, _ = analyzer.classify_negative_freqs(freqs, threshold)

        if protocol.ts and protocol.loc_freq:
            return self._handle_ts_imaginary(
                conf, protocol, freqs, neg_idx, significant, analyzer,
            )
        return self._handle_opt_imaginary(
            conf, protocol, freqs, significant, analyzer,
        )

    def _log_imaginary_localization(
        self,
        conf: Conformer,
        protocol: Protocol,
    ) -> None:
        setup = self._imag_setup(conf, protocol)
        if setup is None or len(setup[1]) == 0:
            return
        freqs, _, analyzer = setup
        threshold = abs(protocol.neg_freq_threshold)
        significant, noise = analyzer.classify_negative_freqs(freqs, threshold)

        if noise:
            self.logger.debug(
                f"Conf {conf.number}: noise imaginary freq(s) ≤ "
                f"{protocol.neg_freq_threshold}i: "
                f"{', '.join(f'{freqs[i]:.2f}' for i in noise)}"
            )
        for i in significant:
            details = analyzer.imag_mode_summary(i, protocol.loc_freq)
            parts = [f"mode {i} ({freqs[i]:.2f})"]
            if "fragments" in details:
                parts.append(
                    ", ".join(f"{k}={v:.1f}%" for k, v in details["fragments"].items())
                )
            if details["top_atoms"]:
                parts.append(
                    "atoms: "
                    + ", ".join(f"{idx}:{a}({p:.1f}%)" for idx, a, p in details["top_atoms"])
                )
            self.logger.debug(f"Conf {conf.number}: significant imag " + " | ".join(parts))

    # ------------------------------------------------------------------
    # Case A: opt + freq (no TS)
    # ------------------------------------------------------------------

    def _handle_opt_imaginary(
        self, conf, protocol, freqs, significant, analyzer,
    ) -> tuple[bool, np.ndarray | None]:
        if len(significant) == 0:
            return False, None
        if not protocol.auto_displace:
            self.logger.warning(
                f"Conf {conf.number}: {len(significant)} negative "
                f"freq(s) > {protocol.neg_freq_threshold}i – auto_displace "
                f"disabled, proceeding anyway"
            )
            return False, None

        mode_idx = significant[0]
        new_geom = analyzer.displace_geometry(mode_idx, protocol.displace_scale)
        self.logger.info(
            f"  Displacing along mode {mode_idx} (freq={freqs[mode_idx]:.2f}) "
            f"and re-optimising"
        )
        return True, new_geom

    # ------------------------------------------------------------------
    # Case B: TS
    # ------------------------------------------------------------------

    def _handle_ts_imaginary(
        self, conf, protocol, freqs, neg_idx, significant, analyzer,
    ) -> tuple[bool, np.ndarray | None]:
        n_sig = len(significant)
        if n_sig == 0:
            return False, None

        loc_freq = protocol.loc_freq
        min_ov = protocol.min_localization
        threshold = protocol.neg_freq_threshold

        sorted_idx = sorted(neg_idx, key=lambda i: abs(freqs[i]), reverse=True)

        def _on_target(mode_i: int) -> bool:
            d = analyzer.delta_positions(mode_i, protocol.displace_scale)
            target_idx = np.unique([a for g in loc_freq for a in g])
            target_pct = float(np.sum(d["percent"][target_idx]))
            self.logger.info(
                f"  Mode {mode_i} ({freqs[mode_i]:.2f}): "
                f"target Δ={target_pct:.1f}% (total Δ={d['total_delta']:.4f} Å)"
            )
            return target_pct >= min_ov

        largest = sorted_idx[0]
        rank2 = sorted_idx[1] if len(sorted_idx) > 1 else None
        rank2_sig = rank2 is not None and abs(freqs[rank2]) > threshold

        largest_on_target = _on_target(largest)
        rank2_on_target = rank2 is not None and rank2_sig and _on_target(rank2)

        match (n_sig, largest_on_target, rank2_sig, rank2_on_target):
            case (1, True, _, _):
                # B.2: single significant, on target → OK
                return False, None

            case (1, False, _, _):
                # B.3: single significant, NOT on target → deactivate
                top = analyzer.imag_mode_summary(largest, fragments=loc_freq)
                atom_info = "; ".join(f"{s} {a}" for a, s, p in top["top_atoms"])
                self.logger.warning(
                    f"Conf {conf.number}: TS mode NOT on target. "
                    f"Largest displacement on atoms: {atom_info}"
                )
                conf.active = False
                return False, None

            case (_, True, False, _):
                # B.4: largest on target, rank2 is noise/absent → OK
                return False, None

            case (_, True, True, _):
                # B.5: largest on target, rank2 significant → displace rank2
                new_geom = analyzer.displace_geometry(rank2, protocol.displace_scale)
                self.logger.info(
                    f"  TS: mode {largest} on target, displacing along "
                    f"2nd mode {rank2} ({freqs[rank2]:.2f}) and re-optimising"
                )
                return True, new_geom

            case (_, False, _, True):
                # B.6: largest NOT on target, rank2 on target → displace largest
                new_geom = analyzer.displace_geometry(largest, protocol.displace_scale)
                self.logger.info(
                    f"  TS: 2nd mode {rank2} on target, displacing along "
                    f"mode {largest} ({freqs[largest]:.2f}) and re-optimising"
                )
                return True, new_geom

        # Fallback: no TS mode localised on target
        top = analyzer.imag_mode_summary(largest, fragments=loc_freq)
        atom_info = "; ".join(f"{s} {a}" for a, s, p in top["top_atoms"])
        self.logger.warning(
            f"Conf {conf.number}: no TS mode localised on target. "
            f"Largest mode on atoms: {atom_info}"
        )
        conf.active = False
        return False, None
