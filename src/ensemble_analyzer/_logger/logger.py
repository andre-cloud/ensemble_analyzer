import logging
import threading
from collections import defaultdict
from tabulate import tabulate
import time
from typing import Generator, Optional, Any, Dict, List, Union
from contextlib import contextmanager
from datetime import timedelta



from ensemble_analyzer.constants import DEBUG, LOG_FORMAT



level_default = logging.DEBUG if DEBUG else logging.INFO



class Logger(logging.Logger): 
    """
    Custom Logger class with enhanced formatting and specialized event methods for EnAn.
    """

    ARROW = "→"
    TICK = "✓"
    FAIL = "✗"
    WARNING = "⊗"
    SPLIT = "|"


    def __init__(self, name: str, level: int = level_default) -> None:
        """Initialize the custom Logger.

        Args:
            name: Logger name.
            level: Logging level. Defaults to DEBUG or INFO based on settings.
        """
        super().__init__(name, level=level)

        self._timers: Dict[str, float] = {}
        # Job counter of the running step ([i/N] on the conformer lines) and
        # per-step notes (one aggregated line instead of one warning per conformer)
        self._jobs_lock = threading.Lock()
        self._jobs_total = 0
        self._jobs_done: set = set()
        self._notes: Dict[str, List[int]] = defaultdict(list)
    # ===
    # Application Event
    # ===
    
    def application_input_received(self, config: Dict[str,Any]) -> None: 
        """
        Log the initial configuration summary.

        Args:
            config (Dict[str, Any]): Dictionary of run parameters (ensemble size, protocols, etc.).

        Returns:
            None
        """

        self._separator("Calculation Input")
        self.info(f"Ensemble: {config.get('conformers', 'N/A')} conformer(s)")
        self.info(f"Protocols: {config.get('len_protocols', 'N/A')}")
        self.info(f"Temperature: {config.get('temperature', 'N/A')} K")
        self.info(f"CPU cores: {config.get('cpu', 'N/A')}")
        if config.get('restart', False):
            self.info("Mode: RESTART")
        self.info('')
        self.info('Protocol Steps:')
        for protocol in config.get('protocols', []):
            self.info(f"{protocol.number:03d}. {self.ARROW} {str(protocol)} {self.SPLIT} {protocol.calculation_level} " +
                      (f"{self.SPLIT} {protocol.comment}" if protocol.comment else "" ) + 
                      f"\n {protocol.thr}")            
        self._separator()

    def application_correct_end(self, total_time: timedelta, total_conformers: int) -> None:
        """Log the successful end of the application with timing."""
        self._separator("Calculation COMPLETED")
        self.info(f"Total elapsed time: {total_time}")
        self.info(f"Final conformers: {total_conformers}")
        self._separator()


    # ===
    # Protocols Event
    # ===
    
    def protocol_start(self, number: int, level: str, functional: str, basis: str, active_conformers: int,
                       header: Optional[str] = None, subtitle: Optional[str] = None) -> None:
        """
        Log the header of a protocol step and start its timer.

        Args:
            number (int): Protocol ID.
            level (str): Calculation level (e.g. "OPT+FREQ").
            functional (str): DFT functional.
            basis (str): Basis set.
            active_conformers (int): Number of conformers entering this step.
            header (str, optional): Rest of the title line (level of theory, calculator, solvent, charge).
            subtitle (str, optional): Second line (CPU layout, roots, comment).

        Returns:
            None
        """
        title = f"STEP {number} {self.SPLIT} {level} {self.SPLIT} " + (header or f"{functional}/{basis}")
        sub = f"{active_conformers} conformers" + (f" {self.SPLIT} {subtitle}" if subtitle else "")
        self.info("")
        self.info("=" * 70)
        self.info(f" {title}")
        self.info(f" {sub}")
        self.info("=" * 70)
        self._start_timer(f"protocol_{number}")

    def protocol_end(self, number: int, active_conformers: int, deactivated: int,
                     data_file: Optional[str] = None) -> float:
        """Log the closing line of a protocol step; return its elapsed time [s]."""
        elapsed = self._stop_timer(f"protocol_{number}")
        removed = f", {deactivated} removed" if deactivated else ""
        data = f" {self.SPLIT} data: {data_file}" if data_file else ""
        self.info("")
        self.info(f"Step {number} done in {timedelta(seconds=round(elapsed))} {self.SPLIT} "
                  f"{active_conformers} active{removed}{data}")
        self.info("")
        return elapsed

    # === 
    # Calculation Events
    # ===

    def begin_jobs(self, total: int) -> None:
        """Reset the job counter for the ``total`` calculations of a step."""
        with self._jobs_lock:
            self._jobs_total = total
            self._jobs_done = set()

    def _job_counter(self, conformer_id: int) -> Optional[str]:
        """``[ i/N]`` for the first result of a conformer, None for a repeated one (retry)."""
        with self._jobs_lock:
            if conformer_id in self._jobs_done:
                return None
            self._jobs_done.add(conformer_id)
            total = max(self._jobs_total, len(self._jobs_done))
            width = len(str(total))
            return f"[{len(self._jobs_done):>{width}}/{total}]"

    def calculation_start(self, conformer_id: int, protocol_number: int, count: int) -> None:
        """Log the start of a single conformer calculation (debug only)."""
        self.debug(f"{count:03d}. {self.ARROW} CONF {conformer_id:03d} {self.SPLIT} Protocol {protocol_number}")

    def calculation_success(self, conformer_id: int, protocol_number: int, energy: float, gibbs: float,
                            elapsed_time: float, frequencies: Optional[Any] = None,
                            note: Optional[str] = None) -> None:
        """
        Log the one line of a finished conformer calculation.

        Args:
            conformer_id (int): Conformer ID.
            protocol_number (int): Protocol ID.
            energy (float): Electronic energy [Eh].
            gibbs (float): Gibbs free energy [Eh] (unused, kept for the callers).
            elapsed_time (float): Duration [s].
            frequencies (np.ndarray, optional): Frequencies [cm-1], for the imaginary count.
            note (str, optional): Extra text (accepted state, reference, ...).

        Returns:
            None
        """
        counter = self._job_counter(conformer_id)
        head = f"{counter} {self.TICK}" if counter else f"  {self.ARROW} retry"
        text = (f"{head} CONF {conformer_id:03d} {self.SPLIT} E = {energy:.6f} [Eh] "
                f"{self.SPLIT} t = {elapsed_time:.1f} [s]")
        if frequencies is not None and len(frequencies) > 0:
            imag = [f for f in frequencies if f < 0]
            text += f" {self.SPLIT} imag {len(imag)}"
            if len(imag):
                text += f' ({", ".join(f"{i:.2f}" for i in imag)})'
        if note:
            text += f" {self.SPLIT} {note}"
        self.info(text)

    def calculation_failed(self, conformer_id: int, reason: str = "calculation failed") -> None:
        """Log the one line of a failed conformer calculation and note it for the step warnings."""
        counter = self._job_counter(conformer_id) or ""
        self.warning(f"{counter} {self.FAIL} CONF {conformer_id:03d} {self.SPLIT} {reason} {self.ARROW} deactivated".strip())
        self.note("failed", conformer_id)

    def missing_previous_thermo(self, conformer_id: int) -> None:
        """Note that thermochemical data is unavailable for a conformer (one line per step)."""
        self.debug(f'No previous thermochemical data found for conformer {conformer_id}: setting G, H, S, ZPVE to NaN.')
        self.note("no_thermo", conformer_id)

    # ===
    # Step notes
    # ===

    def note(self, kind: str, conformer_id: int) -> None:
        """Record a per-conformer event of the running step, reported once by :meth:`pop_notes`."""
        with self._jobs_lock:
            if conformer_id not in self._notes[kind]:
                self._notes[kind].append(conformer_id)

    def pop_notes(self) -> Dict[str, List[int]]:
        """Return and clear the notes of the running step."""
        with self._jobs_lock:
            notes = {k: sorted(v) for k, v in self._notes.items() if v}
            self._notes = defaultdict(list)
        return notes

    # ===
    # Pruning Events
    # ===

    def pruning_start(self, protocol_number: int, conformer_count: int) -> None:
        """Start the pruning timer (debug only)."""
        self.debug(f"Starting pruning for protocol {protocol_number}")
        self.debug(f"Conformers before pruning: {conformer_count}")
        self._start_timer(f"pruning_{protocol_number}")

    def pruning_summary(self, protocol_number: int, initial_count: int, final_count: int, deactivated_count: int,
                        details: Optional[List[str]] = None) -> None:
        """
        Log the pruning line(s) of a step.

        Args:
            protocol_number (int): Protocol ID.
            initial_count (int): Conformers before pruning.
            final_count (int): Conformers after pruning.
            deactivated_count (int): Number of removed conformers.
            details (List[str], optional): One line per criterion; a single short one is put on the same line.

        Returns:
            None
        """
        elapsed = self._stop_timer(f"pruning_{protocol_number}")
        self.debug(f"Pruning completed in {elapsed:.4f}s, deactivated: {deactivated_count}")
        head = f"Pruning: {initial_count} {self.ARROW} {final_count}"
        details = details or []
        self.info("")
        if len(details) <= 2 and all(len(d) < 50 for d in details):
            self.info(" | ".join([head] + details))
            return
        self.info(head)
        for d in details:
            self.info(f"  {d}")

    def skip_pruning(self, protocol_number: int) -> None:
        """Log that pruning was skipped for a protocol."""
        self.debug(f'Pruning skipped for Protocol Step {protocol_number} (no_prune).')

    # ===
    # Analysis Events
    # ===

    def pca_analysis(self, conformer_count: int, n_clusters: Optional[int], include_hydrogen: bool, output_file: str) -> None:
        """Log PCA analysis parameters."""
        self.info("")
        self.info("PCA Analysis:")
        self.info(f"  Conformers: {conformer_count}")
        if n_clusters:
            self.info(f"  Clusters: {n_clusters}")
        self.info(f"  Include H: {include_hydrogen}")
        self.info(f"  Output: {output_file}")
    
    # ===
    # Checkpoint Events
    # ===
    
    def checkpoint_saved(self, conformer_count: int) -> None:
        """Log that a checkpoint was saved."""
        self.debug(f"Checkpoint saved: {conformer_count} conformers ")
    
    # ===
    # Spectra Events
    # ===

    def spectra_start(self, protocol_number: int) -> None:
        """Start the spectra timer (debug only)."""
        self.debug(f"Starting spectra convolution for protocol {protocol_number}")
        self._start_timer(f"spectra_{protocol_number}")

    def spectra_end(self, protocol_number: int) -> None:
        """Log the spectra timing (debug only)."""
        elapsed = self._stop_timer(f"spectra_{protocol_number}")
        self.debug(f"Spectra convolution completed in {elapsed:.4f}s")

    def spectra_skip(self, graph_type: str) -> None:
        """Note that a graph type has no data in this step (debug only)."""
        self.debug(f'No calculation of {graph_type} graphs. Skipping')

    def converter_str(self, i: Union[int, float]) -> str:
        """Format a numeric value for display."""
        if isinstance(i, float):
            return f"{i:.2f}"
        return f"{i}"

    def spectra_result(self, graph_type: str, parameters: Dict, msg: str) -> None:
        """Log the raw parameters of a spectra convolution (debug only)."""
        res = [f"{k}: {self.converter_str(v)}" for k, v in parameters.items()]
        self.debug(f"{graph_type}: {msg} " + "  ".join(res))

    def spectra_lines(self, results: List[Dict]) -> None:
        """
        Log one line per convoluted spectrum.

        Args:
            results (List[Dict]): ``BaseGraph.compute_spectrum`` results (graph_type, shift,
                fwhm, unit, similarity, similarity_unweighted, reference, converged, file).

        Returns:
            None
        """
        results = [r for r in results if r]
        if not results:
            return
        self.info("")
        self.info("Spectra:")
        for r in results:
            unit = r.get("unit", "")
            shift = f"{r['shift']:+.2f} [{unit}]" if unit == "eV" else f"{r['shift']:.2f}"
            text = f"  {r['graph_type']:<4} shift {shift}, FWHM {r['fwhm']:.2f} [{unit}]"
            if r.get("reference"):
                text += f", similarity {r['similarity']:.1f} [%]"
                if r.get("similarity_unweighted") is not None:
                    text += f" (unweighted {r['similarity_unweighted']:.1f} [%])"
                text += f" vs {r['reference']}"
            else:
                text += " (defaults, no reference)"
            if r.get("file"):
                text += f"  {self.ARROW} {r['file']}"
            self.info(text)
            if r.get("reference") and not r.get("converged", True):
                self.warning(f"{self.WARNING} {r['graph_type']} fit did not converge: defaults used")

    # ===
    # Performance Tracking
    # ===

    def _start_timer(self, key: str) -> None:
        """Start a named timer."""
        self._timers[key] = time.perf_counter()
    
    def _stop_timer(self, key: str) -> float:
        """Stop a named timer and return the elapsed time.

        Args:
            key: Timer identifier.

        Returns:
            float: Elapsed time in seconds, or 0.0 if timer not found.
        """
        if key not in self._timers:
            return 0.0
        elapsed = time.perf_counter() - self._timers[key]
        del self._timers[key]
        return elapsed

    # ===
    # Formatting
    # ===

    def _separator(self, title: str = "", char: str = "=", width: int = 70):
        """Print a separator line."""
        if title:
            self.info(f"\n{char * width}")
            self.info(f"{title:^{width}}")
            self.info(f"{char * width}")
        else:
            self.info(f"{char * width}")
    
    def table(self, title: Optional[str], data: Any, headers: Union[List[str], str], **kwargs) -> None:
        """
        Print a table with ``tabulate`` (``simple`` format).

        Args:
            title (str, optional): Line printed above the table.
            data (Any): Rows (list of lists/tuples) or a dict of columns (with ``headers="keys"``).
            headers (Union[List[str], str]): Column headers.
            **kwargs: Accepted for compatibility (old separator options), ignored.

        Returns:
            None
        """
        self.info("")
        if title:
            self.info(title)
            self.info("")
        self.info(tabulate(data, headers=headers, tablefmt="simple", disable_numparse=True))

    def run_summary(self, steps: List[Dict], final_lines: List[str], total_time: timedelta) -> None:
        """
        Log the end-of-run summary.

        Args:
            steps (List[Dict]): One dict per step (step, type, level, n_in, n_out, time, warnings).
            final_lines (List[str]): Lines on the final ensemble, failed conformers and files.
            total_time (timedelta): Wall time of the run.

        Returns:
            None
        """
        self.info("")
        self.info("=" * 70)
        self.info(" SUMMARY")
        self.info("=" * 70)
        rows = [[s["step"], s["type"], s["level"], f"{s['n_in']} {self.ARROW} {s['n_out']}",
                 str(timedelta(seconds=round(s["time"]))), s.get("warnings") or "-"] for s in steps]
        if rows:
            self.info(tabulate(rows, headers=["Step", "Type", "Level", "In → Out", "Time", "Warnings"],
                               tablefmt="simple", disable_numparse=True))
            self.info("")
        for line in final_lines:
            self.info(line)
        self.info(f"Total time: {timedelta(seconds=round(total_time.total_seconds()))}")
        self.info("=" * 70)

    @contextmanager
    def track_operation(self, operation_name: str, **context: Any) -> Generator[None, None, None]:
        """Context manager to track operation duration."""
        start = time.perf_counter()
        context_str = ", ".join(f"{k}={v}" for k, v in context.items())
        context_suffix = f" ({context_str})" if context_str else ""
        self.debug(f"Starting {operation_name}{context_suffix}")

        try:
            yield
        except Exception as e:
            elapsed = time.perf_counter() - start
            self.error(
                f"Operation '{operation_name}' failed after {elapsed:.2f}s{context_suffix}: {e}"
            )
            raise
        else:
            elapsed = time.perf_counter() - start
            self.debug(f"Completed {operation_name}{context_suffix} in {elapsed:.2f}s")


class ColoredFormatter(logging.Formatter):
    """Log formatter with optional ANSI color support."""

    COLORS = {
        logging.DEBUG: "\033[90m",
        logging.INFO: "",
        logging.WARNING: "\033[33m",
        logging.ERROR: "\033[31m",
        logging.CRITICAL: "\033[1;31m",
    }
    RESET = "\033[0m"

    def __init__(self, fmt: Optional[str] = None, datefmt: Optional[str] = None, use_colors: bool = False) -> None:
        super().__init__(fmt, datefmt)
        self.use_colors = use_colors

    def format(self, record: logging.LogRecord) -> str:
        """Format a log record, optionally wrapping with ANSI color codes."""
        msg = super().format(record)
        if not self.use_colors:
            return msg
        return f"{self.COLORS.get(record.levelno, self.RESET)}{msg}{self.RESET}"


def create_logger(
    output_file: str,
    debug: bool = False,
    logger_name: str = "enan",
    disable_color: bool = False,
) -> Logger:
    """
    Create the EnAn logger writing to *output_file*.

    Args:
        output_file: Output log filename
        debug: Enable debug level logging
        logger_name: Logger name (default: "enan")
    """
    log = Logger(name=logger_name)

    handler = logging.FileHandler(output_file, mode="a")
    handler.setLevel(logging.DEBUG if debug else logging.INFO)
    handler.setFormatter(ColoredFormatter(LOG_FORMAT, use_colors=not disable_color))

    log.setLevel(logging.DEBUG if debug else logging.INFO)
    log.addHandler(handler)

    # Disable noisy third-party loggers
    logging.getLogger("matplotlib").setLevel(logging.WARNING)
    logging.getLogger("numba").setLevel(logging.WARNING)

    log.debug(f"Logger initialized | Debug: {debug} | Output: {output_file}")
    return log
