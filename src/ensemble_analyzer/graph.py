from typing import Optional, List, Union
import os

from ensemble_analyzer.constants import VIBRO_OR_ELECTRO, CHIRALS, GRAPHS
from ensemble_analyzer._spectral.base import BaseGraph
from ensemble_analyzer._spectral.experimental import ExperimentalGraph
from ensemble_analyzer._spectral.compare import ComparedGraph
from ensemble_analyzer.protocol.protocol import Protocol
from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer._logger.logger import Logger


def main_spectra(ensemble: List[Conformer], protocol: Protocol, log: Logger, invert: bool, interested_area: List[float], shift: Optional[Union[List[float],float,None]] = None, fwhm: Optional[Union[List[float],float,None]] = None, read_pop: Optional[str] = None, definition: Optional[int] = 4, norm_exp: bool = False) -> List[dict]:
    """
    Main driver for generating computed spectra for a specific protocol step.

    Iterates through available graph types (IR, VCD, UV, ECD), instantiates
    the appropriate generator class, and triggers the computation/convolution
    of the spectra.

    Args:
        ensemble (List[Conformer]): List of conformers containing spectral data.
        protocol (Protocol): The protocol step configuration.
        log (Logger): Logger instance.
        invert (bool): Whether to invert the y-axis (useful for VCD/ECD).
        interested_area (List[float]): Spectral range of interest for weighting.
        shift (Optional[Union[List[float], float]]): Spectral shift parameter(s).
        fwhm (Optional[Union[List[float], float]]): Full Width at Half Maximum parameter(s).
        read_pop (Optional[str]): Protocol ID to read Boltzmann populations from.
        definition (Optional[int]): Resolution of the spectral grid (10^definition points).
        norm_exp (bool): With an experimental spectrum, write the experimental and
            computed spectra scaled to the experimental ``|max|`` instead of [-1, 1].

    Returns:
        List[dict]: One ``BaseGraph.compute_spectrum`` result per computed spectrum.
    """

    log.spectra_start(protocol_number=protocol.number)
    results = []
    for graph_type in GRAPHS:
        ref = None
        fname = f"{graph_type.lower()}_ref.dat"
        if os.path.exists(os.path.join(os.getcwd(), fname)):
            ref = ExperimentalGraph(confs=[], protocol=protocol, graph_type=graph_type, log=log, interested_area=interested_area.get(VIBRO_OR_ELECTRO[graph_type]), norm_exp=norm_exp)
            ref.read()


        graph = BaseGraph(
            confs=ensemble,
            graph_type=graph_type,
            log=log,
            protocol=protocol,
            ref=ref,
            invert=(graph_type in CHIRALS) and invert,
            shift_user=shift.get(VIBRO_OR_ELECTRO[graph_type], None),
            fwhm_user=fwhm.get(VIBRO_OR_ELECTRO[graph_type], None),
            read_population=read_pop,
            definition=int(definition),
            norm_exp=norm_exp,
        )

        res = graph.compute_spectrum()
        if res:
            results.append(res)

    log.spectra_end(protocol_number=protocol.number)
    return results

def plot_comparative_graphs(log, idxs=None, show=False, nm=True, show_ref_weight=False, norm_exp=False) -> None:
    """
    Generate comparison plots overlaying spectra from different protocol steps.

    Args:
        log (Logger): Logger instance.
        idxs (Optional[List[int]]): List of protocol IDs to include in the plot.
        show (bool): Whether to display the plot interactively.
        nm (bool): Whether to plot x-axis in nanometers (for UV/ECD).
        show_ref_weight (bool): Whether to overlay the weighting function used for matching.
        norm_exp (bool): Spectra scaled to the experimental intensities (physical y labels).

    Returns:
        None
    """
    
    for graph_type in GRAPHS:
        experimental_file = f"{graph_type.upper()}_ref_norm.xy" if os.path.exists(f"{graph_type.upper()}_ref_norm.xy") else None
        
        comp = ComparedGraph(graph_type=graph_type, experimental_file=experimental_file, log=log, protocol_index=idxs, nm=nm, norm_exp=norm_exp)
        if len(comp.data) > 0:
            comp.plot(show=show, show_ref_weight=show_ref_weight)

    from ensemble_analyzer._nmr.plot import plot_nmr_comparisons
    plot_nmr_comparisons(log, idxs=idxs, show=show)