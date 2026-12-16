import pytest
import numpy as np
from unittest.mock import MagicMock
from datetime import timedelta
from ensemble_analyzer._logger.logger import Logger
from ensemble_analyzer._title import title


class TestLoggerEvents:

    @pytest.fixture
    def log(self):
        l = Logger("test_logger")
        l.info = MagicMock()
        l.debug = MagicMock()
        l.warning = MagicMock()
        l.error = MagicMock()
        l.critical = MagicMock()
        return l

    def test_application_input_received(self, log):
        config = {
            "conformers": 5, "len_protocols": 2, "temperature": 298.15,
            "cpu": 4, "restart": False, "protocols": []
        }
        log.application_input_received(config)
        assert log.info.call_count > 1

    def test_application_input_received_with_restart(self, log):
        config = {
            "conformers": 5, "len_protocols": 2, "temperature": 298.15,
            "cpu": 4, "restart": True, "protocols": []
        }
        log.application_input_received(config)
        assert any("RESTART" in str(c) for c in log.info.call_args_list)

    def test_application_correct_end(self, log):
        log.application_correct_end(timedelta(seconds=10), 5)
        log.info.assert_any_call("Total elapsed time: 0:00:10")
        log.info.assert_any_call("Final conformers: 5")

    def test_calculation_start(self, log):
        log.calculation_start(1, 1, 1)
        assert "CONF 001" in log.debug.call_args[0][0]
        log.info.assert_not_called()

    def test_missing_previous_thermo(self, log):
        """One note per conformer, no warning line: the step report prints one aggregated line."""
        log.missing_previous_thermo(1)
        log.missing_previous_thermo(3)
        log.missing_previous_thermo(1)
        log.warning.assert_not_called()
        assert log.pop_notes() == {"no_thermo": [1, 3]}

    def test_pruning_start(self, log):
        log.pruning_start(1, 50)
        assert "pruning_1" in log._timers
        log.debug.assert_any_call("Starting pruning for protocol 1")

    def test_pruning_summary(self, log):
        log._timers["pruning_1"] = 0.0
        log.pruning_summary(1, 50, 30, 20, details=["duplicates: 0"])
        log.info.assert_any_call("Pruning: 50 → 30 | duplicates: 0")

    def test_pruning_summary_long_details(self, log):
        long = "energy window 3.5 [kcal/mol]: 20 removed (CONF 005 4.19, 009 4.02, 017 4.11)"
        log.pruning_summary(1, 50, 30, 20, details=[long, "duplicates: 0"])
        log.info.assert_any_call("Pruning: 50 → 30")
        log.info.assert_any_call(f"  {long}")

    def test_skip_pruning(self, log):
        log.skip_pruning(1)
        log.warning.assert_not_called()
        assert "Pruning skipped" in log.debug.call_args[0][0]

    def test_pca_analysis(self, log):
        log.pca_analysis(50, 5, True, "pca.pdf")
        log.info.assert_any_call("PCA Analysis:")
        log.info.assert_any_call("  Conformers: 50")

    def test_pca_analysis_no_clusters(self, log):
        log.pca_analysis(50, None, False, "pca.pdf")
        log.info.assert_any_call("  Include H: False")

    def test_checkpoint_saved(self, log):
        log.checkpoint_saved(10)
        args, _ = log.debug.call_args
        assert "Checkpoint saved" in args[0]

    def test_spectra_start(self, log):
        log.spectra_start(1)
        assert "spectra_1" in log._timers

    def test_spectra_end(self, log):
        log._timers["spectra_1"] = 0.0
        log.spectra_end(1)
        assert "Spectra convolution completed" in log.debug.call_args[0][0]
        log.info.assert_not_called()

    def test_spectra_skip(self, log):
        """A spectrum with no data in the step is not worth a line in output.out."""
        log.spectra_skip("IR")
        log.warning.assert_not_called()
        log.info.assert_not_called()
        assert "No calculation of IR graphs" in log.debug.call_args[0][0]

    def test_converter_str(self, log):
        assert log.converter_str(3.14159) == "3.14"
        assert log.converter_str(5) == "5"

    def test_spectra_result(self, log):
        log.spectra_result("IR", {"Shift": 1.0, "FWHM": 10.0}, "Done")
        assert "Shift: 1.00" in log.debug.call_args[0][0]

    def test_spectra_lines(self, log):
        log.spectra_lines([
            {"graph_type": "IR", "shift": 0.85, "fwhm": 5.74, "unit": "cm⁻¹", "reference": "ir_ref.dat",
             "similarity": 99.64, "similarity_unweighted": 84.64, "converged": True, "file": "IR_p1_comp.xy"},
            {"graph_type": "UV", "shift": 0.0, "fwhm": 0.25, "unit": "eV", "reference": None,
             "similarity": None, "converged": True, "file": "UV_p1_comp.xy"},
        ])
        lines = [c[0][0] for c in log.info.call_args_list]
        assert "Spectra:" in lines
        assert any(l.startswith("  IR") and "FWHM 5.74 [cm⁻¹]" in l and "similarity 99.6 [%]" in l
                   and "unweighted 84.6 [%]" in l and "IR_p1_comp.xy" in l for l in lines)
        assert any(l.startswith("  UV") and "shift +0.00 [eV]" in l and "defaults, no reference" in l for l in lines)

    def test_spectra_lines_fit_not_converged(self, log):
        log.spectra_lines([{"graph_type": "ECD", "shift": 0.0, "fwhm": 0.25, "unit": "eV",
                            "reference": "ecd_ref.dat", "similarity": 10.0, "converged": False}])
        assert "fit did not converge" in log.warning.call_args[0][0]

    def test_spectra_lines_empty(self, log):
        log.spectra_lines([])
        log.info.assert_not_called()

    def test_run_summary(self, log):
        log.run_summary(
            steps=[{"step": 0, "type": "OPT+FREQ", "level": "r2SCAN-3c", "n_in": 61, "n_out": 29,
                    "time": 6149.2, "warnings": None}],
            final_lines=["Failed conformers: none"], total_time=timedelta(seconds=6200))
        text = "\n".join(c[0][0] for c in log.info.call_args_list)
        assert "SUMMARY" in text and "61 → 29" in text and "1:42:29" in text
        assert "Failed conformers: none" in text and "Total time: 1:43:20" in text

    def test_table(self, log):
        log.table("Results", [["a", "1.00"], ["b", "2.00"]], ["Name", "Value [eV]"])
        table = log.info.call_args[0][0]
        assert table.splitlines()[0].split() == ["Name", "Value", "[eV]"]
        assert set(table.splitlines()[1].replace(" ", "")) == {"-"}   # tabulate "simple"

    def test_timer_stop_unknown(self, log):
        assert log._stop_timer("nonexistent") == 0.0
