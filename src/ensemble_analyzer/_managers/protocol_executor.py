
from typing import List
import copy
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.protocol.protocol import Protocol
from ensemble_analyzer._logger.logger import Logger
from ensemble_analyzer.ensemble_io import save_snapshot
from ensemble_analyzer.graph import main_spectra
from ensemble_analyzer.clustering import execute_PCA, get_ensemble

from ensemble_analyzer._managers.calculation_config import CalculationConfig
from ensemble_analyzer._managers.checkpoint_manager import CheckpointManager
from ensemble_analyzer._managers.calculation_executor import CalculationExecutor
from ensemble_analyzer._managers.pruning_manager import PruningManager

from ensemble_analyzer.calculators.base import ML_CALCULATORS, SUBPROCESS_ML_CALCULATORS
from ensemble_analyzer.constants import boltzmann_distribution, MIN_RETENTION_RATE, EH_TO_KCAL



class ProtocolExecutor:
    """
    Executes an entire protocol step on the full ensemble.
    
    Coordinates the loop over conformers, triggers the pruning stage,
    and manages post-protocol analysis (spectra, snapshots).
    """
    
    def __init__(
        self,
        config: CalculationConfig,
        logger: Logger,
        checkpoint_manager: CheckpointManager
    ) -> None:
        """
        Initialize the protocol executor.

        Args:
            config (CalculationConfig): Global configuration.
            logger (Logger): Application logger.
            checkpoint_manager (CheckpointManager): For saving intermediate states.
        """
        self.config = config
        self.logger = logger
        self.checkpoint_manager = checkpoint_manager
        self.calculator = CalculationExecutor(config, logger)
        self.pruning_manager = PruningManager(logger, self.config.include_H)
        self.protocols: List[Protocol] = []   # whole workflow (NMR references need earlier steps)
        self.step_summaries: List[dict] = []  # one row per executed step, for the end-of-run summary
        self._failed: dict = {}               # conformer -> reason, for the running step
        self.failed_all: List[tuple] = []     # (step, conformer, reason) over the whole run
        self._step: int = -1
    
    def execute(
        self,
        conformers: List[Conformer],
        protocol: Protocol
    ) -> None:
        """
        Run the provided protocol on the given ensemble.

        Steps:
        1. Run QM calculations for all active conformers.
        2. Perform pruning (energy + geometry).
        3. Generate reports and snapshots.
        4. Compute spectra.

        Args:
            conformers (List[Conformer]): The ensemble to process.
            protocol (Protocol): The protocol step definition.
        """

        from ensemble_analyzer._managers.step_report import StepReport, step_header, step_type

        entered = [c.number for c in conformers if c.active]
        self._step = protocol.number
        header, subtitle = step_header(protocol, cpu=self.config.cpu)
        self.logger.protocol_start(
            number=protocol.number,
            level=step_type(protocol),
            functional=protocol.functional,
            basis=protocol.basis,
            active_conformers=len(entered),
            header=header,
            subtitle=subtitle,
        )

        # NMR reference molecules (optimisation + shielding, cached across steps)
        nmr_refs = {}
        if isinstance(getattr(protocol, "nmr", None), dict):
            from ensemble_analyzer._managers.nmr_reference import NMRReferenceRunner
            nmr_refs = NMRReferenceRunner(self.config, self.logger).ensure(
                protocol, self.protocols or [protocol]
            )

        # Run calculations
        self._failed = {}
        self._run_calculations(conformers, protocol)

        active_count = len([c for c in conformers if c.active])
        if active_count == 0:
            self.logger.warning(f"All conformers inactive — skipping pruning, spectra, and reports for protocol {protocol.number}")
            self.checkpoint_manager.save(conformers, self.logger)
            elapsed = self.logger.protocol_end(protocol.number, 0, len(entered))
            self.step_summaries.append({"step": protocol.number, "type": step_type(protocol),
                                        "level": f"{protocol.functional}/{protocol.basis}" if protocol.basis else str(protocol.functional),
                                        "n_in": len(entered), "n_out": 0, "time": elapsed,
                                        "warnings": "all failed" if entered else "no conformers"})
            return

        self.logger.pruning_start(protocol.number, active_count)

        self._set_relative_energies(conformers=conformers, protocol=protocol)

        self.pruning_manager.prune_ensemble(conformers=conformers, protocol=protocol)
        self.pruning_manager.calculate_relative_energies(conformers=conformers, temperature=self.config.temperature, protocol=protocol)
        conformers = sorted(conformers)

        # Post-pruning PCA
        cluster_removed = []
        if protocol.clustering:
            self.logger.debug("Starting PCA" + f" {protocol.cluster=}")
            before = {c.number for c in conformers if c.active}
            if execute_PCA(
                confs=[c for c in conformers if c.active],
                ncluster=int(protocol.cluster) if (isinstance(protocol.cluster, (int, float)) and protocol.cluster > 1) else None,
                fname=f"PCA_after_pruning_protocol_{protocol.number}.png",
                title=f"PCA after pruning protocol {protocol.number}",
                log=self.logger,
                include_H=self.config.include_H,
                set_=True,
                n_jobs=self.config.cpu,
            ):
                conformers = get_ensemble(conformers, self.logger)
                cluster_removed = sorted(before - {c.number for c in conformers if c.active})
                if cluster_removed:
                    # populations over the conformers kept by the clustering
                    self.pruning_manager.calculate_relative_energies(
                        conformers=conformers, temperature=self.config.temperature, protocol=protocol)

        final_active = len([c for c in conformers if c.active])
        details = self._pruning_details()
        if cluster_removed:
            details.append(f"clustering: {len(cluster_removed)} removed")
        self.logger.pruning_summary(
            protocol_number=protocol.number,
            initial_count=active_count,
            final_count=final_active,
            deactivated_count=active_count - final_active,
            details=details,
        )
        dup = self._duplicates_table()
        if dup:
            self.logger.table(None, dup, "keys")

        # Save snapshot
        save_snapshot(f"ensemble_after_{protocol.number}.xyz", conformers, self.logger)

        # Spectra and NMR are computed here and reported with the step
        spectra, nmr_result = [], None
        if final_active > 0:
            spectra = main_spectra(
                conformers,
                protocol,
                self.logger,
                invert=self.config.invert,
                read_pop=protocol.read_population,
                fwhm=self.config.fwhm,
                shift=self.config.shift,
                definition=self.config.definition,
                interested_area=self.config.interested,
                norm_exp=self.config.norm_exp,
            ) or []

            if isinstance(getattr(protocol, "nmr", None), dict):
                from ensemble_analyzer._nmr.analysis import process_nmr_step
                try:
                    nmr_result = process_nmr_step(conformers, protocol, nmr_refs, self.logger)
                except Exception as e:
                    self.logger.error(f"NMR analysis of protocol {protocol.number} failed: {e}")

        report = StepReport(
            conformers=conformers,
            protocol=protocol,
            logger=self.logger,
            temperature=self.config.temperature,
            entered=entered,
            failed=dict(self._failed),
            pruning=self.pruning_manager,
            cluster_removed=cluster_removed,
            spectra=spectra if isinstance(spectra, list) else [],
            nmr=nmr_result,
        )
        data_file = report.render() if final_active > 0 else None

        # Protocol end
        elapsed = self.logger.protocol_end(
            number=protocol.number,
            active_conformers=final_active,
            deactivated=len(entered) - final_active,
            data_file=data_file,
        )
        self.step_summaries.append(report.summary_row(elapsed))

        retention_rate = final_active / active_count if active_count > 0 else 1.0

        if retention_rate < MIN_RETENTION_RATE and (not (isinstance(protocol.cluster, int) and protocol.cluster > 1)):
            self.logger.critical(
                f'✗ Ensemble reduce by {(1-retention_rate)*100:.1f}%.'
            )
            if protocol.block_on_retention_rate:
                self.logger.critical(f'\t{self.logger.WARNING} threshold: {MIN_RETENTION_RATE*100:.0f}%.\n\t{self.logger.WARNING} Breaking!')
                raise RuntimeError("Calculation ended for too much pruning")

    def _pruning_details(self) -> List[str]:
        try:
            lines = self.pruning_manager.summary_lines()
        except Exception:
            return []
        return lines if isinstance(lines, list) else []

    def _duplicates_table(self):
        try:
            table = self.pruning_manager.duplicates_table()
        except Exception:
            return None
        return table if isinstance(table, dict) else None

    def _run_calculations(
        self,
        conformers: List[Conformer],
        protocol: Protocol
    ) -> None:
        """
        Run QM jobs for pending conformers.

        Jobs run one at a time on all CPUs. If the protocol sets cpu_per_job,
        cpu // cpu_per_job QM jobs run at the same time instead.

        Args:
            conformers (List[Conformer]): List of conformers.
            protocol (Protocol): Current protocol.
        """

        pending = [c for c in conformers
                   if c.active and str(protocol.number) not in c.energies]
        n_done = len([c for c in conformers if c.active]) - len(pending)
        if n_done:
            self.logger.info(f"{n_done} conformers already computed (restart)")
        if not pending:
            return

        self.logger.begin_jobs(len(pending))

        cpu_per_job = protocol.cpu_per_job
        calculator = protocol.calculator.lower()
        in_process = calculator in ML_CALCULATORS and calculator not in SUBPROCESS_ML_CALCULATORS
        if cpu_per_job and cpu_per_job < self.config.cpu and not in_process:
            self._run_parallel(conformers, pending, protocol, cpu_per_job)
            return

        for i, c in enumerate(pending, 1):
            success = self.calculator.execute(i, c, protocol, self.config.cpu)
            if not success:
                self._mark_failed(c)
            self.checkpoint_manager.save(conformers, self.logger)

        self.checkpoint_manager.save(conformers, self.logger, log=True)

    def _mark_failed(self, conf: Conformer) -> None:
        """Deactivate a conformer whose calculation failed and log its line."""
        conf.active = False
        reasons = getattr(self.calculator, "failure_reason", None)
        reason = reasons.pop(conf.number, None) if isinstance(reasons, dict) else None
        reason = reason if isinstance(reason, str) else "calculation failed"
        self._failed[conf.number] = reason
        self.failed_all.append((self._step, conf.number, reason))
        self.logger.calculation_failed(conf.number, reason)

    def _run_parallel(
        self,
        conformers: List[Conformer],
        pending: List[Conformer],
        protocol: Protocol,
        cpu_per_job: int
    ) -> None:
        """
        Run QM jobs for pending conformers, several at a time.

        Each job works on a copy of its conformer. The result is copied back
        and checkpointed here, in the main thread, once the job finishes.

        Args:
            conformers (List[Conformer]): Full ensemble, for the checkpoint.
            pending (List[Conformer]): Conformers still to calculate.
            protocol (Protocol): Current protocol.
            cpu_per_job (int): CPUs given to each job.
        """
        workers = self.config.cpu // cpu_per_job
        self.logger.debug(
            f"Running {len(pending)} jobs, {workers} at a time with {cpu_per_job} CPU each"
        )

        def run(i, conf):
            copy_conf = copy.deepcopy(conf)
            ok = self.calculator.execute(i, copy_conf, protocol, cpu_per_job)
            return ok, copy_conf

        with ThreadPoolExecutor(max_workers=workers) as pool:
            jobs = {pool.submit(run, i, c): c for i, c in enumerate(pending, 1)}
            for job in as_completed(jobs):
                c = jobs[job]
                try:
                    success, done = job.result()
                except BaseException:
                    # Stop like the serial loop: don't start queued jobs or mark this one inactive
                    pool.shutdown(wait=False, cancel_futures=True)
                    raise
                c.__dict__.update(done.__dict__)
                if not success:
                    self._mark_failed(c)
                self.checkpoint_manager.save(conformers, self.logger)

        self.checkpoint_manager.save(conformers, self.logger, log=True)

    def _set_relative_energies(self, conformers: List[Conformer], protocol: Protocol) -> None:
        """
        Calculate and store relative energies for active conformers.

        Args:
            conformers (List[Conformer]): The full ensemble.
            protocol (Protocol): Current protocol for energy retrieval.
        """
        active = [conf for conf in conformers if conf.active]
        if not active:
            return
        energies = np.array([conf.get_energy(protocol_number=protocol.number) for conf in active])
        rel_energies = (energies - min(energies)) * EH_TO_KCAL

        for idx, conf in enumerate(active): 
            conf.energies.set(protocol_number=str(protocol.number), property='Erel', value=rel_energies[idx])
        return
