from pathlib import Path

from ._ml_base import BaseMlCalc
from .base import register_calculator


@register_calculator("gxtb")
class GxtbCalc(BaseMlCalc):
    """g-xTB through an external xtb binary (``GXTBCOMMAND``), see enan_calculators._gxtb.

    Single points, optimisations (ASE LBFGS/Sella with the ``--grad`` gradient) and
    numerical frequencies, like the other ASE calculators; excited states through
    the ``qe`` and ``deltascf`` protocol keys.
    """

    label = "gxtb"
    default_method = "g-xTB"
    uses_task = False

    def _calculator_kwargs(self) -> dict:
        if self.conf is not None:
            folder = Path(self.conf.folder) / f"protocol_{self.protocol.number}" / "gxtb"
        else:
            folder = Path("gxtb")
        kwargs = {
            "cpu": self.cpu,
            "directory": str(folder),
            "spinpol": self.protocol.mult > 1,
        }
        # set by the ΔSCF runner: MOM occupations, guess orbitals, own folder
        kwargs.update(getattr(self, "extra_kwargs", None) or {})
        return kwargs
