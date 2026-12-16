
from typing import List
import time
import datetime

from dataclasses import dataclass

from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.protocol.protocol import Protocol
from ensemble_analyzer.ensemble_io import save_snapshot
from ensemble_analyzer.graph import plot_comparative_graphs
from ensemble_analyzer.clustering import execute_PCA

from ensemble_analyzer._logger.logger import Logger

from ensemble_analyzer._managers.checkpoint_manager import CheckpointManager
from ensemble_analyzer._managers.protocol_manager import ProtocolManager
from ensemble_analyzer._managers.protocol_executor import ProtocolExecutor
from ensemble_analyzer._managers.calculation_config import CalculationConfig

from ensemble_analyzer.constants import MIN_RETENTION_RATE, MIN_CONFORMERS_FOR_PCA


@dataclass
class CalculationOrchestrator:
    """
    High-level controller for the entire analysis workflow.
    
    Manages the sequence of protocols, handles global restart logic,
    and triggers finalization steps.
    """

    conformers: List[Conformer]
    protocols: List[Protocol]
    config: CalculationConfig
    logger: Logger

    
    def __post_init__(self) -> None:
        """
        Initialize managers and executor after dataclass initialization.
        """
        # Managers
        self.checkpoint_manager = CheckpointManager()
        self.protocol_manager = ProtocolManager()
        
        # Executor
        self.protocol_executor = ProtocolExecutor(self.config, self.logger, self.checkpoint_manager)
        self.protocol_executor.protocols = list(self.protocols)
    
    def run(self) -> None:
        """
        Execute the full calculation workflow.
        
        Iterates through the protocol list starting from the configured step,
        delegating execution to ProtocolExecutor.
        """

        start_time = time.perf_counter()
        initial_conf = len(self.conformers)
        # Initial PCA if needed
        if  initial_conf > MIN_CONFORMERS_FOR_PCA:
            self.logger.pca_analysis(
                conformer_count=initial_conf,
                n_clusters=None,
                include_hydrogen=self.config.include_H,
                output_file="initial_pca.png"
            )
            execute_PCA(
                self.conformers,
                None,
                "initial_pca.png",
                "PCA analysis of Conf Search",
                self.logger,
                set_=False,
                include_H=self.config.include_H,
                n_jobs=self.config.cpu,
            )
        
        # Protocol loop
        protocols_to_run = self.protocols[self.config.start_from_protocol:]
        self.logger.debug(protocols_to_run)
        
        for protocol in protocols_to_run:
            # Save last protocol marker
            self.protocol_manager.save_last_completed(protocol.number)
            
            # Execute protocol
            self.protocol_executor.execute(self.conformers, protocol)
        
        # Final processing
        self._finalize(initial_number = initial_conf, staring_time=start_time)
    
    def _finalize(self, initial_number: int, staring_time) -> None:
        """
        Perform final wrap-up tasks after all protocols are done.

        - Saves final ensemble and checkpoint.
        - Generates comparative plots.
        - Logs total execution time and statistics.

        Args:
            initial_number (int): The initial number of conformers.
            starting_time (float): The workflow start time (from time.perf_counter).
        """

        # Sort final ensemble
        self.conformers = sorted(self.conformers)
        save_snapshot("final_ensemble.xyz", self.conformers, self.logger)
        
        # Final checkpoint
        self.checkpoint_manager.save(self.conformers, self.logger)
        
        # Comparative graphs
        plot_comparative_graphs(self.logger, norm_exp=self.config.norm_exp)
        
        total_time = datetime.timedelta(seconds=time.perf_counter()-staring_time)
        final_count = len([c for c in self.conformers if c.active])

        self.logger.run_summary(
            steps=self.protocol_executor.step_summaries,
            final_lines=self._final_lines(),
            total_time=total_time,
        )

        retention_rate = final_count / initial_number if initial_number > 0 else 0.0
        # Log critical if whole complex retention rate is < MIN_RETENTION_RATE
        if retention_rate < MIN_RETENTION_RATE:
            self.logger.critical(
                f'✗ Ensemble has reduced by {(1-retention_rate)*100:.1f}%.\n'
                f'\t{self.logger.WARNING} threshold: {MIN_RETENTION_RATE*100:.0f}%.'
            )


        self.logger.info("CALCULATIONS COMPLETED SUCCESSFULLY")

    def _final_lines(self) -> list:
        """Final ensemble, failed conformers and files of the end-of-run summary."""
        import glob
        lines = []
        active = [c for c in self.conformers if c.active]
        summaries = self.protocol_executor.step_summaries
        if active and summaries:
            last = str(summaries[-1]["step"])
            pops = sorted(((c.energies[last].Pop, c.number) for c in active
                           if last in c.energies and c.energies[last].Pop == c.energies[last].Pop),
                          reverse=True)
            shown, total = [], 0.0
            for pop, num in pops:
                shown.append(f"{num:03d} {pop:.1f}")
                total += pop
                if total >= 90:
                    break
            if shown:
                lines.append(f"Final ensemble, conformers up to 90 [%] of the population (step {last}):")
                lines.append("  CONF " + " | ".join(shown) + " [%]")
        failed = self.protocol_executor.failed_all
        lines.append("Failed conformers: " + ("; ".join(f"{n:03d} (step {s}, {r})" for s, n, r in failed)
                                               if failed else "none"))
        files = ["final_ensemble.xyz"] + sorted(glob.glob("step_*.json")) + sorted(glob.glob("*_p*_comp.xy"))
        lines.append("Files: " + " | ".join(files))
        return lines
