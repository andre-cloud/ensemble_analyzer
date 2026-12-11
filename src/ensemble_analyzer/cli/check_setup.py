#!/usr/bin/env python3
import shutil
import os
import sys
import importlib.util
from pathlib import Path

# Colors for output
GREEN = '\033[92m'
RED = '\033[91m'
YELLOW = '\033[93m'
RESET = '\033[0m'

def log_pass(msg) -> None:
    """Print a success message in green."""
    print(f"[{GREEN}PASS{RESET}] {msg}")

def log_fail(msg) -> None:
    """Print a failure message in red."""
    print(f"[{RED}FAIL{RESET}] {msg}")

def log_warn(msg) -> None:
    """Print a warning message in yellow."""
    print(f"[{YELLOW}WARN{RESET}] {msg}")

def check_python_dependencies() -> bool:
    """
    Verify that all required Python libraries are installed and importable.

    Returns:
        bool: True if all critical dependencies are found.
    """

    print(f"\n{'-'*20} 1. Checking Python Dependencies {'-'*20}")
    required = ['numpy', 'scipy', 'matplotlib', 'ase', 'numba', 'sklearn', 'tabulate', 'InquirerPy', 'textual',
                'sella']
    all_pass = True
    
    for lib in required:
        if importlib.util.find_spec(lib) is not None:
            log_pass(f"Library found: {lib}")
        else:
            log_fail(f"Library MISSING: {lib}")
            all_pass = False
    
    # Check EnAn package itself
    if importlib.util.find_spec("ensemble_analyzer") is not None:
        log_pass("Ensemble Analyzer package is installed and importable.")
    else:
        log_fail("Ensemble Analyzer package NOT found. Did you run 'pip install .'?")
        all_pass = False
        
    return all_pass

def check_orca() -> bool:
    """
    Verify ORCA installation and environment configuration.
    
    Checks:
    1. 'orca' executable in PATH.
    2. 'ORCAVERSION' environment variable.

    Returns:
        bool: True if ORCA is correctly configured.
    """

    print(f"\n{'-'*20} 2. Checking ORCA Configuration {'-'*20}")
    
    # Check 1: Executable in PATH
    orca_path = shutil.which("orca")
    if orca_path:
        log_pass(f"ORCA executable found at: {orca_path}")
    else:
        log_fail("ORCA executable NOT found in PATH.")
        return False

    # Check 2: Environment Variable
    version_env = os.environ.get("ORCAVERSION")
    if version_env:
        log_pass(f"ORCAVERSION environment variable is set to: {version_env}")
    else:
        log_fail("ORCAVERSION environment variable is MISSING.")
        print(f"   {YELLOW}Hint: export ORCAVERSION='x.y.z' in your shell config.{RESET}")
        return False
        
    return True

def check_gaussian() -> None:
    """
    Check for Gaussian availability (Optional).
    Looks for 'g16' or 'g09' in PATH.
    """

    print(f"\n{'-'*20} 3. Checking Gaussian Configuration {'-'*20}")

    g16_path = shutil.which("g16")
    g09_path = shutil.which("g09")

    if g16_path:
        log_pass(f"Gaussian 16 found at: {g16_path}")
    elif g09_path:
        log_pass(f"Gaussian 09 found at: {g09_path}")
    else:
        log_warn("Gaussian executable (g16/g09) NOT found. (Optional if using ORCA)")

def check_nwchem() -> None:
    """
    Check for NWChem availability (Optional).
    Looks for 'nwchem' or 'nwchem_openmpi' in PATH.
    """

    print(f"\n{'-'*20} 4. Checking NWChem Configuration {'-'*20}")

    nwchem_path = shutil.which("nwchem") or shutil.which("nwchem_openmpi")
    if nwchem_path:
        log_pass(f"NWChem executable found at: {nwchem_path}")
    else:
        log_warn("NWChem executable NOT found. (Optional if using ORCA)")

def check_gxtb() -> None:
    """
    Check for g-xTB (optional: calculator 'gxtb', qe steps, Δg-xTB).
    Binary from GXTBCOMMAND, else xtb_ST-gxtb / xtb on PATH; parameters from gxtbPARAM.
    """

    print(f"\n{'-'*20} 4b. Checking g-xTB Configuration {'-'*20}")

    try:
        from enan_calculators._gxtb import gxtb_command
        cmd = gxtb_command()
    except FileNotFoundError:
        log_warn("g-xTB binary NOT found (set GXTBCOMMAND or put xtb_ST-gxtb on PATH). "
                 "(Optional: needed only for calculator 'gxtb')")
        return
    log_pass(f"g-xTB command: {' '.join(cmd)}")
    exe = shutil.which(cmd[0]) or cmd[0]
    try:
        with open(exe, "rb") as fh:
            head = fh.read(4096)
    except OSError:
        head = b""
    if head.startswith(b"#!") and b"docker" in head:
        log_warn("g-xTB runs through a Docker wrapper: fine for local tests, not for production "
                 "(use the native Linux binary on the cluster)")
    param = os.environ.get("gxtbPARAM")
    if param and os.path.isfile(param):
        log_pass(f"g-xTB parameter file: {param}")
    elif param:
        log_warn(f"gxtbPARAM={param} does not exist")
    else:
        log_warn("gxtbPARAM not set: needed by xtb_ST-gxtb (excited states, AX/FX variants)")


def _optional(module: str, found: str, missing: str) -> bool:
    """PASS ``found`` if ``module`` is importable, else WARN ``missing``."""
    ok = importlib.util.find_spec(module) is not None
    log_pass(found) if ok else log_warn(missing)
    return ok

def check_prism() -> None:
    """
    Check for PRISM Pruner (optional: prune_method 'prism' / 'prism_rotcorr').
    """

    _optional("prism_pruner",
              "PRISM Pruner found (prune_method 'prism' / 'prism_rotcorr' available).",
              "PRISM Pruner NOT installed (needed only for prune_method 'prism'/'prism_rotcorr'). "
              "Install: pip install \"ensemble-analyzer[prism]\"")

def check_rdkit() -> None:
    """
    Check for RDKit (optional: NMR references given as SMILES).
    """

    _optional(
            "rdkit", "RDKit found (NMR references from SMILES available).",
            "RDKit NOT installed (needed only for NMR references given as SMILES; bundled "
            "references such as TMS and .xyz files work without it). "
            "Install: conda install -c conda-forge rdkit  or  pip install \"ensemble-analyzer[nmr]\""
        )

def check_tblite() -> None:
    """
    Check for TBLite (semi-empirical tight-binding) availability.
    """

    print(f"\n{'-'*20} 5. Checking TBLite (Tight Binding) and PRISM Pruner {'-'*20}")

    _optional("tblite", "TBLite library found.",
              "TBLite NOT installed. Install: pip install \"ensemble-analyzer[tblite]\"")

def check_mlip() -> None:
    """
    Check optional MLIP dependencies (AIMNet, UMA, MACE).
    """

    print(f"\n{'-'*20} 6. Checking MLIPs {'-'*20}")

    _optional("aimnet", "aimnet library found.",
              "aimnet NOT installed. Install: pip install \"ensemble-analyzer[aimnet]\"")
    _optional("torch", "PyTorch found.", "PyTorch NOT installed. Required by aimnet/uma/mace.")
    # UMA / FAIRChem: one backend (fairchem-core v2, UMA-architecture models)
    fairchem_ok = _optional(
        "fairchem", "UMA/FAIRChem (fairchem-core) library found.",
        "UMA/FAIRChem (fairchem-core) NOT installed. Install: pip install \"ensemble-analyzer[uma]\"")

    # fairchem-core needs e3nn>=0.5: EnAn rebuilds MACE models for the installed
    # e3nn, so both can share one environment (see enan_calculators._mace).
    if importlib.util.find_spec("mace") is not None:
        e3nn_version = _package_version("e3nn")
        note = " (models rebuilt for e3nn >= 0.5)" if e3nn_version and not e3nn_version.startswith("0.4") else ""
        log_pass(f"MACE library found, e3nn {e3nn_version or '?'}{note}.")
    elif fairchem_ok:
        log_warn(
            "MACE NOT installed. Next to UMA/FAIRChem install it without its e3nn pin: "
            "pip install \"ensemble-analyzer[ml]\" && pip install --no-deps mace-torch"
        )
    else:
        log_warn("MACE NOT installed. Install: pip install \"ensemble-analyzer[mace]\"")


def _package_version(name: str) -> str | None:
    """Installed version of a distribution, None if missing."""
    from importlib.metadata import PackageNotFoundError, version
    try:
        return version(name)
    except PackageNotFoundError:
        return None

def _check_env_dir(var: str, unset_msg: str) -> None:
    """Report an optional directory environment variable."""
    value = os.environ.get(var)
    if not value:
        log_warn(f"{var} not set. {unset_msg}")
    elif Path(value).is_dir():
        log_pass(f"{var} = {value}")
    else:
        log_warn(f"{var} = {value} (directory does not exist yet)")

def check_models_dir() -> None:
    """Check ENAN_MODELS_DIR environment variable."""
    _check_env_dir("ENAN_MODELS_DIR", "ML models default to ~/.ensemble_analyzer/models/")

def check_templates_dir() -> None:
    """Check ENAN_TEMPLATES_DIR environment variable."""
    print(f"\n{'-'*20} 7. Checking Protocol Wizard Templates {'-'*20}")
    _check_env_dir("ENAN_TEMPLATES_DIR",
                   "Protocol Wizard user templates default to ~/.ensemble_analyzer/template/")

def main() -> None:
    """Run the complete installation check suite."""
    
    print("Running Ensemble Analyzer Installation Check...\n")
    
    deps_ok = check_python_dependencies()
    orca_ok = check_orca()
    check_gaussian()
    check_nwchem()
    check_gxtb()
    check_tblite()
    check_prism()
    check_rdkit()
    check_mlip()
    check_models_dir()
    check_templates_dir()

    print(f"\n{'-'*50}")
    if deps_ok and orca_ok:
        print(f"{GREEN}SUCCESS: Installation looks correct! You are ready to run EnAn.{RESET}")
        sys.exit(0)
    else:
        print(f"{RED}FAILURE: Critical issues found. Please fix the errors above.{RESET}")
        sys.exit(1)

if __name__ == "__main__":
    main()
