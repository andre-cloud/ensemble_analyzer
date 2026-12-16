
from typing import List
import copy
import time
import datetime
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

        # Start protocol
        self.logger.protocol_start(
            number=protocol.number,
            level=protocol.calculation_level,
            functional=protocol.functional,
            basis=protocol.basis,
            active_conformers=len([c for c in conformers if c.active])
        )
        
        protocol_start_time = time.perf_counter()

        # NMR reference molecules (optimisation + shielding, cached across steps)
        nmr_refs = {}
        if isinstance(getattr(protocol, "nmr", None), dict):
            from ensemble_analyzer._managers.nmr_reference import NMRReferenceRunner
            nmr_refs = NMRReferenceRunner(self.config, self.logger).ensure(
                protocol, self.protocols or [protocol]
            )

        # Run calculations
        self._run_calculations(conformers, protocol)
        
        protocol_elapsed = time.perf_counter() - protocol_start_time
        
        self.logger.info(
            f"\nTotal elapsed time for protocol {protocol.number}: "
            f"{datetime.timedelta(seconds=protocol_elapsed)}"
        )

        active_count = len([c for c in conformers if c.active])
        if active_count == 0:
            self.logger.warning(f"All conformers inactive — skipping pruning, spectra, and reports for protocol {protocol.number}")
            self.checkpoint_manager.save(conformers, self.logger)
            return

        self.generate_report("Summary Before Pruning", conformers=conformers, protocol=protocol)
        
        self.logger.pruning_start(protocol.number, active_count)
        
        self._set_relative_energies(conformers=conformers, protocol=protocol)

        self.pruning_manager.prune_ensemble(conformers=conformers, protocol=protocol)
        self.pruning_manager.calculate_relative_energies(conformers=conformers, temperature=self.config.temperature, protocol=protocol)
        conformers = sorted(conformers)
        
        final_active = len([c for c in conformers if c.active])
        
        self.logger.pruning_summary(
            protocol_number=protocol.number,
            initial_count=active_count,
            final_count=final_active,
            deactivated_count=active_count - final_active
        )

        # Post-pruning PCA
        if protocol.clustering:
            self.logger.debug("Starting PCA" + f" {protocol.cluster=}")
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
        
        self.generate_report("Summary After Pruning", conformers=conformers, protocol=protocol)

        if final_active > 0:
            self.generate_energy_report(conformers=conformers, protocol_number=protocol.number, T=self.config.temperature)

        # Save snapshot
        save_snapshot(f"ensemble_after_{protocol.number}.xyz", conformers, self.logger)

        # Generate spectra
        if final_active > 0:
            main_spectra(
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
            )

            if isinstance(getattr(protocol, "nmr", None), dict):
                from ensemble_analyzer._nmr.analysis import process_nmr_step
                try:
                    process_nmr_step(conformers, protocol, nmr_refs, self.logger)
                except Exception as e:
                    self.logger.error(f"NMR analysis of protocol {protocol.number} failed: {e}")

            from ensemble_analyzer.protocol.deltascf import is_spectrum
            if is_spectrum(protocol):
                from ensemble_analyzer._managers.autodscf_report import process_autodscf_step
                try:
                    process_autodscf_step(conformers, protocol, self.logger)
                except Exception as e:
                    self.logger.error(f"ΔSCF spectrum report of protocol {protocol.number} failed: {e}")

            if isinstance(getattr(protocol, "qe", None), dict) or (
                getattr(protocol, "deltascf", None) and protocol.calculator.lower() == "gxtb"
            ):
                from ensemble_analyzer._managers.qe_report import process_qe_step
                try:
                    process_qe_step(conformers, protocol, self.logger, self.config.temperature)
                except Exception as e:
                    self.logger.error(f"QE report of protocol {protocol.number} failed: {e}")
        
        # Protocol end
        self.logger.protocol_end(
            number=protocol.number,
            active_conformers=final_active,
            deactivated=active_count - final_active
        )

        retention_rate = final_active / active_count if active_count > 0 else 1.0

        if retention_rate < MIN_RETENTION_RATE and (not (isinstance(protocol.cluster, int) and protocol.cluster > 1)):
            self.logger.critical(
                f'✗ Ensemble reduce by {(1-retention_rate)*100:.1f}%.'
            )
            if protocol.block_on_retention_rate:
                self.logger.critical(f'\t{self.logger.WARNING} threshold: {MIN_RETENTION_RATE*100:.0f}%.\n\t{self.logger.WARNING} Breaking!')
                raise RuntimeError("Calculation ended for too much pruning")
    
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
        if not pending:
            return

        cpu_per_job = protocol.cpu_per_job
        calculator = protocol.calculator.lower()
        in_process = calculator in ML_CALCULATORS and calculator not in SUBPROCESS_ML_CALCULATORS
        if cpu_per_job and cpu_per_job < self.config.cpu and not in_process:
            self._run_parallel(conformers, pending, protocol, cpu_per_job)
            return

        for i, c in enumerate(pending, 1):
            success = self.calculator.execute(i, c, protocol, self.config.cpu)
            if not success:
                # if not protocol.skip_opt_fail:
                #     raise RuntimeError(
                #         f"Critical failure for Conf {c.number} — "
                #         "set skip_opt_fail: true in the protocol to bypass"
                #     )
                c.active = False
            self.checkpoint_manager.save(conformers, self.logger)

        self.checkpoint_manager.save(conformers, self.logger, log=True)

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
        self.logger.info(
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
                    c.active = False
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


    def generate_energy_report(self, conformers: List[Conformer], protocol_number: int, T:float) -> None:
        """
        Log a tabular summary of the ensemble energetic status.

        Args:
            conformers (List[Conformer]): List of conformers to report.
            protocol_number (Union[str, int]): Protocol ID for energy retrieval.
            T (float): Temperature [K] for Boltzmann averaging.
        """

        CONFS = [i for i in conformers if i.active]
        if not CONFS:
            self.logger.warning(f"No active conformers for energy report (protocol {protocol_number})")
            return

        protocol_number_str = str(protocol_number)
        E = np.array([i.energies[protocol_number_str].E for i in CONFS])
        E_ZPVE = np.array(
            [
                i.energies[protocol_number_str].E + i.energies[protocol_number_str].zpve
                for i in CONFS
            ]
        )
        H = np.array(
            [
                i.energies[protocol_number_str].E + i.energies[protocol_number_str].H
                for i in CONFS
            ]
        )
        G = np.array([i.energies[protocol_number_str].G for i in CONFS])

        # Boltzmann populations
        _, E_boltz = boltzmann_distribution(E, T)
        _, E_ZPVE_boltz = boltzmann_distribution(E_ZPVE, T)
        _, H_boltz = boltzmann_distribution(H, T)
        _, G_boltz = boltzmann_distribution(G, T)

        averages = [[
            f'{T:.2f}',
            float(np.sum(E * E_boltz)),
            float(np.sum(E_ZPVE * E_ZPVE_boltz)),
            float(np.sum(H * H_boltz)),
            float(np.sum(G * G_boltz)),
        ]]

        rows = [
            [
                f"Conf {i.number}",
                E[idx],
                f"{float(E_boltz[idx]*100):.2f}",
                E_ZPVE[idx],
                f"{float(E_ZPVE_boltz[idx]*100):.2f}",
                H[idx],
                f"{float(H_boltz[idx]*100):.2f}",
                G[idx],
                f"{float(G_boltz[idx]*100):.2f}",
            ]
            for idx, i in enumerate(CONFS)
        ]

        headers=["Conformer", "E [Eh]", "Boltzmann Pop. on E", "E+ZPVE [Eh]", "Boltzmann Pop. on E+ZPVE", "H [Eh]", "Boltzmann Pop. on H", "G [Eh]", "Boltzmann Pop. on G"]

        self.logger.table(
            title="Energetic Summary of the active conformers", 
            data= rows, 
            headers=headers,
            width=50, 
            char = '*'
        )

        headers=["T [K]", "E_av [Eh]", "E+ZPVE_av [Eh]", "H_av [Eh]", "G_av [Eh]"]
        self.logger.table(
            title="Ensemble Average Energies", 
            data=averages,
            headers=headers, 
            width=50, 
            char = '*',
        )

        return


    def generate_report(self, title:str, conformers: List[Conformer], protocol: Protocol) -> None:
        """
        Log a tabular summary of the ensemble status.

        Args:
            title (str): Title for the table.
            conformers (List[Conformer]): List of conformers to report.
            protocol (Protocol): Current protocol context.
        """

        headers = ["Conformers",
        "E [Eh]",
        "G-E [Eh]",
        "G [Eh]",
        "B [cm-1]",
        "∆G [kcal/mol]",
        "Pop [%]",
        "Elap. time [sec]",
        "# Cluster",] + [i for i in list(protocol.verbal_internals())]

        rows = [i.create_log(protocol_number=protocol.number, monitor_internals=protocol.monitor_internals) for i in conformers if i.active]
        
        self.logger.table(title=title, data=rows, headers=headers, width=50, char = '*')