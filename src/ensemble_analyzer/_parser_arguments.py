import argparse
import os
import sys
import json
from typing import List, Union

from importlib.resources import files

from ensemble_analyzer import __version__

_ARTICLE_DOI = "10.1021/acs.jcim.6c00273"
_ARTICLE_BIBTEX = f"""@article{{pellegrini2026ensembleanalyzer,
  title = {{Ensemble Analyzer: An Open-Source Python Framework for Automated Conformer Ensemble Refinement}},
  author = {{Pellegrini, Andrea and Righi, Paolo and Mazzanti, Andrea and Mancinelli, Michele}},
  journal = {{Journal of Chemical Information and Modeling}},
  year = {{2026}},
  volume = {{66}},
  number = {{9}},
  pages = {{5018--5025}},
  doi = {{{_ARTICLE_DOI}}},
  url = {{https://pubs.acs.org/doi/{_ARTICLE_DOI}}}
}}"""


def print_version() -> None:
    """Print the installed version and exit."""
    print(f"ensemble_analyzer {__version__}")
    sys.exit()


_GXTB_ES_BIBTEX = """@article{badorf2026gxtbes,
  author = {B{\\"a}dorf, Benedikt and Campos Gonzalez Angulo, Jorge A. and Hansen, Andreas and
            Aspuru-Guzik, Al{\\'a}n and Grimme, Stefan and Froitzheim, Thomas},
  title = {Bright emitters, light computations: Screening {TADF} and {INVEST} emitters by
           excited-state extended general tight binding},
  journal = {ChemRxiv},
  year = {2026},
  doi = {10.26434/chemrxiv.15013339}
}"""


def print_citation() -> None:
    """Print the BibTeX entry and DOI of the article and exit."""
    print(f"BibTeX:\n{_ARTICLE_BIBTEX}\n")
    print(f"DOI: {_ARTICLE_DOI}")
    print("\nIf you use g-xTB excited states (qe steps, or deltascf with calculator gxtb), also cite:\n")
    print(_GXTB_ES_BIBTEX)
    sys.exit()


def print_help_protocol() -> None:
    """
    Print a detailed JSON template for the protocol file and exit.
    
    Displays the structure required for defining computational steps,
    including available keys like functional, basis, solvent, etc.
    """

    example = json.dumps(
        {
            "0": {
                "functional": "str: DEFINE THE DFT FUNCTIONAL",
                "basis": "str: DEFINE THE BASIS SET FOR THE CALCULATION. DEFAULT: def2-svp",
                "opt": "bool: TRUE IF WANT TO OPTIMIZE. DEFAULT: False",
                "freq": "bool: TRUE IF WANT ANALYTICAL FREQUENCY CALCULATION. DEFAULT: False",
                "ts": "bool: TRUE FOR TRANSITION STATE OPTIMIZATION. REQUIRES opt: true. DEFAULT: False",
                "freq_fact": "float: FREQUENCY SCALE FACTOR",
                "mult": "int: DEFINE THE MULTIPLICITY OF THE SYSTEM. DEFAULT: 1",
                "charge": "int: DEFINE THE CHARGE OF THE SYSTEM. DEFAULT: 0",
                "solv": {
                    "solvent": "str|null: NAME OF THE SOLVENT. IF GAS PHASE DEFINE AS NULL",
                    "smd": "bool: TRUE IF SMD MODEL EMPLOYED FOR IMPLICIT CALCULATION, ELSE CPCM USE",
                    "_comment": "SOLV KEYWORD CAN BE OMITTED, AND A GAS PHASE CALCULATION WILL BE CARRIED OUT.",
                },
                "add_input": "str: ADDITIONAL INPUT TO BE PASSED TO THE CALCULATOR. NO SANITY CHECK ON THIS BLOCK! USE WITH CARE. DEFAULT null",
                "thrG": "float: ADD SPECIAL THRESHOLD FOR THIS PECULIAR STEP OF THE PROTOL FOR thrG, IF NOT PRESENT, THE DEFAULT ONE WILL BE USED",
                "thrB": "float: ADD SPECIAL THRESHOLD FOR THIS PECULIAR STEP OF THE PROTOL FOR thrB, IF NOT PRESENT, THE DEFAULT ONE WILL BE USED",
                "thrGMAX": "float: ADD SPECIAL THRESHOLD FOR THIS PECULIAR STEP OF THE PROTOL FOR thrGMAX, IF NOT PRESENT, THE DEFAULT ONE WILL BE USED",
            }
        },
        indent=4,
    )

    txt = f'The protocol file must be a JSON file and it can contain as many calculation parts as desired. These calculations can be single-point, optimizations, solo frequency, or optimization-frequency calculations. The JSON file is formatted as follows. Note that only "func" and "solvent" (if the "solv" keyword is used) are mandatory:\n{example}'

    print(txt)
    sys.exit()


def print_help_threshold() -> None:
    """
    Print the default threshold values from the configuration file and exit.
    
    Explains the pruning parameters (thrG, thrB, thrGMAX) used to filter 
    conformers.
    """

    with open(
        str(
                files("ensemble_analyzer").joinpath("parameters_file/default_threshold.json")
        ),
        "r",
    ) as j:
        contents = json.loads(j.read())
    example = json.dumps(contents, indent=4)

    txt = f"With this JSON file, different pruning parameters can be changed. USE WITH CARE!\nHere, different types of calculations have different thresholds:\n\t- thrG: Refers to the energy (G or E) threshold to consider two conformers equivalent together with thrB.\n\t- thrB: Refers to the rotary constant threshold to consider two conformers equivalent together with thrG.\n\t- thrGMAX: Refers to the maximum energy window considered. Conformers lying above it will be sorted out immediately.\n\nTwo conformers are considered equivalent if G_(CONFi)-G(CONFi-1) < thrG AND B_(CONFi)-B_(CONFi-1) < thrB.\n\nThe default parametes are:\n{example}\n\nIf you want to change only some of the parameters, ALL parameters must be passed.\nDO NOT CHANGE THE KEYWORDS"

    print(txt)
    sys.exit()


def parser_arguments()-> argparse.Namespace:
    """
    Parse command-line arguments for the main Ensemble Analyzer application.

    Defines arguments for input files, molecular parameters, system resources,
    graph plotting settings, and logging options.

    Returns:
        argparse.Namespace: Object containing the parsed arguments.
    """

    parser = argparse.ArgumentParser(
        prog="Ensemble Analyser",
        description="Quickly and easily identify the most important conformers and reduce the computational time",
        add_help=False,
    )

    input_group = parser.add_argument_group("Input Files")
    input_group.add_argument(
        "-e",
        "--ensemble",
        help="The ensemble file. Could be an xyz file (preferably) or other type parsable by OpenBabel",
        required=("--restart" not in sys.argv),
    )
    input_group.add_argument(
        "--restart", help="Restart the calculation", action="store_true"
    )
    input_group.add_argument(
        "-p",
        "--protocol",
        help="JSON file contains the computational protocol. Default: %(default)s",
        default=os.path.join(
            os.path.dirname(__file__), "parameters_file", "default_protocol.json"
        ),
    )

    molecule_group = parser.add_argument_group("Molecule information")
    molecule_group.add_argument(
        "-T",
        "--temperature",
        help="Define the temperature in Kelvin. Default %(default)s",
        default=298.15,
        type=float,
    )
    molecule_group.add_argument(
        "-P",
        "--pressure",
        help="Define the pressure in kPa. Default %(default)s",
        default=101.325,
        type=float,
    )
    molecule_group.add_argument(
        
        "--linear",
        help="Define if molecule is linear.",
        action="store_true",
    )
    molecule_group.add_argument(
        "-alpha",
        "--alpha",
        help="Define alpha value for qRRHO dumping. Default %(default)s",
        default=4,
        type=float,
    )
    molecule_group.add_argument(
        "-cut-off",
        "--cut-off",
        help="Define cut-off frequency value for qRRHO dumping. Default %(default)s",
        default=100,
        type=float,
    )

    molecule_group.add_argument(
        "-incl-H",
        "--include-H",
        help="Include hydrogen atoms in the PCA analysis and in the RMSD calculation. Default %(default)s: hydrogen atoms are excluded from PCA and RMSD",
        action="store_true",
    )
    # molecule_group.add_argument('-no-enantio', '--exclude-enantiomers', help='Exclude the enantiomeric conformation. Default %(default)s: no check with others conformation\'s mirror image is performed', action='store_true')

    system_group = parser.add_argument_group("System Parameters")
    system_group.add_argument(
        "-cpu",
        type=int,
        help="Total number of CPUs (shared between jobs when a protocol sets cpu_per_job). Default: %(default)s",
        default=8,
    )
    
    graph_group = parser.add_argument_group("Graph Parameters")

    graph_group.add_argument(
        "--definition",
        type=int,
        help="Define the Number of samples to generate the linear space of the X axis: 10^definition. USE WITH CAUTION. Default %(default)s",
        default=4,
    )

    graph_group.add_argument(
        "--fwhm-vibro",
        help="Define the Full Width @ Half Maximum (FWHM) for the lorentzian convolution. This can be a single value, a list, or None.",
        default=None,
        type=mix_type, 
        nargs='+'
    )
    graph_group.add_argument(
        "--fwhm-electro",
        help="Define the Full Width @ Half Maximum (FWHM) for the gaussian convolution. This can be a single value, a list, or None.",
        default=None,
        type=mix_type, 
        nargs='+'
    )

    graph_group.add_argument(
        "--shift-vibro",
        help="Define the multiplier of the vibronic graph after the convolution. This can be a single value, a list, or None.",
        default=None,
        type=mix_type, 
        nargs='+'
    )
    graph_group.add_argument(
        "--shift-electro",
        help="Define the shift of the electronic graph after the convolution. This can be a single value, a list, or None.",
        default=None,
        type=mix_type, 
        nargs='+'
    )

    graph_group.add_argument(
        "--interest-vibro",
        help="Define the interested area of the vibronic graph, so that these area can can be centered. This can be a single value, a list, or None.",
        default=None,
        type=mix_type, 
        nargs='+'
    )
    graph_group.add_argument(
        "--interest-electro",
        help="Define the interested area of the electronic graph, so that these area can can be centered. This can be a single value, a list, or None.",
        default=None,
        type=mix_type, 
        nargs='+'
    )

    graph_group.add_argument(
        "--invert",
        help="Invert the CHIRAL computed graph",
        action="store_true",
        default=False,
    )
    graph_group.add_argument(
        "--norm-exp",
        help="With an experimental spectrum, scale the computed spectra to the experimental "
             "maximum (absolute value) and keep the experimental intensities, instead of "
             "normalising everything to [-1, 1]",
        action="store_true",
        default=False,
    )

    log_group = parser.add_argument_group("Parameters for the log")
    log_group.add_argument(
        "-o",
        "--output",
        help="Define the output filename. Default: %(default)s",
        default="output.out",
    )

    log_group.add_argument(
        '--disable-color',
        action='store_true',
        help='Disable colored output'
    )

    help_group = parser.add_argument_group("Get help")
    help_group.add_argument(
        "-h", "--help", action="help", help="Show this help message"
    )
    help_group.add_argument(
        "-h-p",
        "--help-protocol",
        help="Get help to format correctly the protocol JSON-file",
        action="store_true",
    )
    help_group.add_argument(
        "-h-t",
        "--help-threshold",
        help="Get help to format correctly the threshold JSON-file",
        action="store_true",
    )
    help_group.add_argument(
        "-v",
        "--version",
        help="Show the version number and exit",
        action="store_true",
    )
    help_group.add_argument(
        "--cite",
        help="Show the BibTeX entry and DOI of the article and exit",
        action="store_true",
    )

    a = sys.argv
    if "-h-p" in a or "--help-protocol" in a:
        return print_help_protocol()

    if "-h-t" in a or "--help-threshold" in a:
        return print_help_threshold()

    if "-v" in a or "--version" in a:
        return print_version()

    if "--cite" in a:
        return print_citation()

    return parser.parse_args()


def mix_type(values: List[str]) -> Union[bool, float, List[float], None]:
    """Custom argparse type converter for arguments that can be boolean, float, or list of floats.
    
    Used for parameters like --fwhm-vibro which can be:
    - True/False (toggle default)
    - Single float (value)
    - List of floats [min, max] (range)

    Args:
        values: List of strings from command line.

    Returns:
        Union[bool, float, List[float], None]: The parsed value.

    Raises:
        ValueError: If conversion fails or too many arguments are provided.
    """ 

    if values is None: 
        return None 
    if len(values) == 0: 
        return True

    if len(values) == 1:
        v = values[0].lower()
        if v in ["true", "t", "yes", "y", "1"]:
            return True
        if v in ["false", "f", "no", "n", "0"]:
            return False

        # Float singolo
        try:
            return float(values[0])
        except ValueError:
            raise ValueError(f"Cannot convert '{values[0]}' to float or boolean.")
    if len(values) == 2: 
        try: 
            return [float(v) for v in values]
        except ValueError: 
            raise ValueError(f'Cannot convert values {values=} to a float list.')
    if len(values) >2 : 
        raise ValueError('Too many arguments given')
