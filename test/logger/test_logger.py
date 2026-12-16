"""
Tests for the Logger module.
Verifies formatting, timer tracking, and context managers.
"""

import pytest
import time as time_module
import numpy as np
from unittest.mock import MagicMock
from datetime import timedelta
from ensemble_analyzer._logger.logger import Logger

class TestLogger:
    
    @pytest.fixture
    def log(self):
        """Return a Logger instance."""
        l = Logger("test_logger")
        l.info = MagicMock()
        l.debug = MagicMock()
        l.warning = MagicMock()
        l.error = MagicMock()
        l.critical = MagicMock()
        return l

    def test_timers(self, log):
        """Test internal timer logic."""
        log._start_timer("test")
        time_module.sleep(0.01)
        elapsed = log._stop_timer("test")
        assert elapsed > 0.0
        assert log._stop_timer("unknown") == 0.0

    def test_protocol_lifecycle(self, log):
        """Test logging of protocol start/end."""
        log.protocol_start(1, "OPT", "B3LYP", "6-31G", 10)
        assert "protocol_1" in log._timers
        log.info.assert_called()
        
        log.protocol_end(1, 10, 0, data_file="step_1.json")
        assert "protocol_1" not in log._timers
        assert any("Step 1 done in" in c[0][0] and "data: step_1.json" in c[0][0]
                   for c in log.info.call_args_list)

    def test_calculation_success_format(self, log):
        """One line per finished conformer: counter, energy, time, imaginary frequencies."""
        log.begin_jobs(2)
        log.calculation_success(1, 1, -100.0, -100.0, 5.0, np.array([10.0, 20.0]))
        line = log.info.call_args[0][0]
        assert line.startswith("[1/2] ✓ CONF 001")
        assert "E = -100.000000 [Eh]" in line
        assert "t = 5.0 [s]" in line
        assert "imag 0" in line

        log.calculation_success(2, 1, -100.0, -100.0, 5.0, np.array([-50.0, 10.0]))
        line = log.info.call_args[0][0]
        assert line.startswith("[2/2] ✓ CONF 002")
        assert "imag 1 (-50.00)" in line

    def test_calculation_success_retry_not_counted(self, log):
        """A second result of the same conformer (retry after displacement) keeps the counter."""
        log.begin_jobs(3)
        log.calculation_success(7, 1, -1.0, -1.0, 1.0)
        log.calculation_success(7, 1, -1.1, -1.1, 1.0)
        assert "retry" in log.info.call_args[0][0]
        log.calculation_success(8, 1, -1.0, -1.0, 1.0)
        assert log.info.call_args[0][0].startswith("[2/3]")

    def test_calculation_success_without_frequencies(self, log):
        log.begin_jobs(1)
        log.calculation_success(1, 1, -1.0, -1.0, 1.0, None, note="ref N+1")
        line = log.info.call_args[0][0]
        assert "imag" not in line and line.endswith("| ref N+1")

    def test_calculation_failed(self, log):
        log.begin_jobs(1)
        log.calculation_failed(4, "abnormal termination")
        line = log.warning.call_args[0][0]
        assert line.startswith("[1/1] ✗ CONF 004 | abnormal termination")
        assert log.pop_notes() == {"failed": [4]}
        assert log.pop_notes() == {}

    def test_track_operation_context(self, log):
        """Test track_operation context manager."""
        with log.track_operation("Complex Task", param=1):
            pass
        
        assert log.debug.call_count >= 2
        assert "Starting Complex Task (param=1)" in log.debug.call_args_list[0][0][0]
        assert "Completed Complex Task (param=1) in" in log.debug.call_args_list[-1][0][0]

    def test_track_operation_failure(self, log):
        """Test exception handling in track_operation."""
        with pytest.raises(ValueError):
            with log.track_operation("Failing Task"):
                raise ValueError("Oops")
        
        # Check that error was logged with correct partial message
        assert log.error.called
        args, _ = log.error.call_args
        assert "Operation 'Failing Task' failed after" in args[0]