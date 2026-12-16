# Changelog

All notable changes to this project will be documented in this file.
Versions follow the git release tags.


## [Unreleased]

### Added
- **ΔSCF absorption spectra with ORCA 7** (`deltascf` + `nroots` in the same step, see `docs/source/user_guide/deltascf.md`): ORCA's Compound `AutoDeltaSCF` per conformer, transition dipoles and oscillator strengths between non-orthogonal ΔSCF states as UV sticks, Boltzmann-weighted and convoluted like TD-DFT (no ECD); spin purification of energies and intensities (default), ROHF (HF), `energy_interval`, generalised Mulliken–Hush couplings; collapsed, duplicate and non-converged lines dropped and reported; per-conformer table in the step block, every line in `step_<n>.json`. NWChem, g-xTB and ORCA < 7 reject `nroots` on a ΔSCF step.
- `step_<n>.json` for every step, written from the same data as the step block: energies and populations of every conformer that entered the step, why each removed conformer was removed, pruning, Boltzmann averages, excited states, spectra and warnings.

### Changed
- ΔSCF convergence ladder for ORCA ≥ 7: starts from ORCA 7's own default (a bare `DeltaSCF` is freeze-and-release) and never mixes MOM/PMOM with freeze-and-release; ORCA 6.1 (or `ORCAVERSION` unset) keeps the GMF-first ladder.
- `nroots` is converted to an integer when the protocol is read.
- **`output.out` rewritten step by step** (all in English, units in `[...]`, tables with `tabulate`):
  - one line per conformer when its job ends, with a `[i/N]` counter that stays in order with `cpu_per_job` (`✓ CONF 012 | E = … [Eh] | t = … [s] | imag …`, or `✗` with the reason);
  - a richer step header (type, level, calculator, solvent, charge/multiplicity, parallel jobs, nroots, comment);
  - pruning on one line per criterion (energy window with the removed conformers and their ∆E, duplicates, clustering) and a compact duplicate table; no more raw arrays;
  - one table per step after pruning instead of "Summary Before/After Pruning", "Energetic Summary" and "Ensemble Average": ∆G (or ∆E) [kcal/mol], Pop [%], B, imaginary frequencies (ν‡ for TS steps, with a check that each TS has exactly one), monitored internals and clusters, each column only when it has values; a line says what the populations are computed on; Boltzmann averages of E, E+ZPVE, H, G on one line;
  - TD-DFT steps: excited-state table (S1 (f), brightest root (f), largest |R| with ECD, number of roots, E max);
  - ΔSCF spectrum steps (ORCA AutoDeltaSCF): table of S1 (f), brightest line (f), kept/computed lines, E max; QE-g-xTB and g-xTB ΔSCF tables in the same style;
  - NMR steps: one row per nucleus (σ_ref, signals, δ range, couplings, fit to the experimental spectrum), details still in `nmr_p<n>.out`;
  - spectra: one line per computed spectrum (shift, FWHM, similarity with and without weights, file); spectra not computed in a step are no longer listed;
  - per-conformer warnings repeated for every conformer (missing earlier thermochemistry, failed jobs) are gathered in one `Warnings:` line per step;
  - end-of-run summary: one row per step (type, level, conformers in → out, time, warnings), main conformers of the final ensemble, failed conformers, files written.
  - progress messages (job start/end, parser and convolution steps, snapshots, checkpoints, saved plots) are written only with `DEBUG` set.
- `enan_regraph` prints one line per regenerated spectrum, like the step block.

### Fixed
- An ML optimisation that fails (e.g. `FixInternals.adjust_positions did not converge` with a dihedral constraint) no longer stops the whole run: it is retried once from the input geometry with half the `maxstep`, and if it fails again only that conformer is deactivated, with a warning. The retry is shown on the conformer's line and counted in the step warnings.
- The time of an ML optimisation now includes the optimisation itself (it was measured only after it, so `t = 0.0 [s]`).


## [1.5.0] - 2026-12-12

### Added
- **g-xTB through the xtb binary** (`"calculator": "gxtb"`, see `docs/source/user_guide/gxtb.md`): ASE calculator that runs the binary given by `GXTBCOMMAND` (parameters from `gxtbPARAM`), so a new g-xTB release only needs the variables updated; single points, optimisations and numerical frequencies, `cpu_per_job` parallelism; AX / FX tuned-exchange variants selected by the `functional` (`"AX120-g-xTB"`, `"FX250-g-xTB"`).
- **g-xTB excited states for TADF / INVEST emitters** (Bädorf et al., ChemRxiv 2026, doi:10.26434/chemrxiv.15013339):
  - `qe` protocol key (QE-g-xTB): S1, T1 and ΔE_ST from the N+1 / N−1 doublets, reference chosen by the "mixed" rule, per-conformer table, Boltzmann averages, P / NZ / N classes, `qe_summary_protocol_<n>.json`;
  - Δg-xTB: `deltascf` with `"calculator": "gxtb"` (MOM from the restricted S0 orbitals), `"window:NxM"` excitations (default 2x2, as in the paper), lowest S1 and T1 with collapse checks, broken-symmetry singlet by default (`spin_purify` for the Yamaguchi singlet), `opt`/`freq` on S1;
  - per-step properties stored in the checkpoint (`conformer.properties`);
  - `enan_check` g-xTB section (warns when the binary runs through a Docker wrapper), `--cite` prints the preprint, Protocol Wizard `gxtb` calculator, QE section and "TADF/INVEST screening" template.
- **ORCA 7 support**: ORCA 7.0.0 is used exactly like ORCA 6.* (same `ORCAVERSION` handling, same inputs: `%pal`/`nprocs_group`, VCD, ΔSCF convergence ladder); its outputs are read with the ORCA 6 layout (energies, geometries, frequencies, IR/VCD, normal modes, TD-DFT UV/ECD with and without SOC, NMR, ΔSCF), checked on ORCA 7.0.0 runs of the inputs in `test/parsers/data/orca7` against ORCA 6.0.0 (same values within numerical noise).


## [1.4.0] - 2026-12-09

### Added
- **NMR for ORCA, Gaussian and NWChem** (`nmr` protocol key, see `docs/source/user_guide/nmr.md`):
  - shielding and coupling switched on independently; any magnetic isotope (`"1H"`, `"13C"`, `"15N"`, `"2H"`, …), optional subset of atoms (0-based);
  - reference molecules from an `.xyz` file, a bundled geometry (TMS, CFCl3, H3PO4, CH3NO2, NH3, BF3·OEt2, Me2Se, Me4Sn) or a SMILES (RDKit, extra `[nmr]`); optimised at the level of the last ground-state optimisation, shielding at the level of the NMR step, cached and reused by later NMR steps and restarts;
  - Boltzmann averages of σ and J, equivalent nuclei from symmetry and topology (ported from FROGChem), tables in `nmr_p<N>.out` / `.json`;
  - one spectrum per nucleus with the exact spin Hamiltonian, heteronuclear couplings weighted by natural abundance, decoupling, couplings taken from an earlier step, experimental overlay with shift fit; `NMR_<isotope>_comparison.png`;
  - J reported for the requested isotopes whatever the engine used; Protocol Wizard section and "NMR" template; `enan_check` reports RDKit.
- `--version` (`-v`) prints the installed version; `--cite` prints the BibTeX entry and DOI of the article.

### Fixed
- UMA/FAIRChem: predictors are no longer compiled; with unmerged MoLE experts compilation failed on the first forward pass.


## [1.3.0] - 2026-11-25

### Added
- **ΔSCF excited states for ORCA and NWChem** (`deltascf` protocol key, see `docs/source/user_guide/deltascf.md`):
  - excitations written as relative labels (`"HOMO-n->LUMO+m"`) or `"auto"` (dominant transition of a TD-DFT root); no orbital indices to write;
  - reference ground state + TD-DFT reused from a `read_orbitals` step at the same level, otherwise computed per conformer;
  - convergence ladder (ORCA: GMF → FreezeAndRelease → cation guess; NWChem: MOM → IMOM → damped → cation guess) with acceptance checks (converged output, gap to the reference, `<S²>`, state identity vs TD-DFT);
  - automatic spin purification: Yamaguchi AP for open-shell singlets, recoupling of mixed determinants for doublets with three open shells (Hait et al. 2020); high-spin states need none;
  - works with `opt`/`freq`; triplet (Tn) and doublet (Dn) excited states supported;
  - `"excitation": "inherit"`: a ΔSCF step reuses the excitation of a previous ΔSCF step (e.g. ΔSCF optimisation followed by single points with several functionals) with a ground-state SCF reference instead of a TD-DFT one;
  - Protocol Wizard section and "ΔSCF S1" template.

- **Protocol Wizard**:
  - *Insert step* adds a step between existing ones; step references (`read_orbitals`, `read_population`, `deltascf.inherit_from`) are renumbered on insert and remove, and references to a removed step are unset with a warning;
  - general *Read orbitals from step* field (replaces the ΔSCF-only one), by default the previous step of the same QM program (none for the first step, ML potentials and TBLite; the last TD-DFT step for ΔSCF), recomputed while left on the default; steps that read orbitals are marked `[orb←N]`.

### Changed
- **UMA / FAIRChem**: `"uma"` and `"fairchem"` are the same fairchem-core v2 backend (only UMA-architecture checkpoints load there); both now look for weights in `ENAN_MODELS_DIR/fairchem/` and `ENAN_MODELS_DIR/uma/`. The wizard no longer labels `fairchem` as OC-20.
- **MACE**: new foundation model `"omol"` (MACE-OMOL, charge and spin aware, mace-torch ≥ 0.3.14). `calculator: "mace"` now requires a model in `functional` instead of falling back to a non-existent `MACE_model.pt`. Local MACE-POLAR-1 model files (electrostatic, charge and spin aware, mace-torch ≥ 0.3.17 + `graph-longrange`) are recognised and loaded as `PolarMACE`; the e3nn ≥ 0.5 rebuild handles their parameter-free e3nn `Gate` layers and skips compiled (TorchScript) models such as Egret-1.

- **ML model/task table** (`enan_calculators/_model_tasks.py`): tasks/heads supported by the known UMA, eSEN, AllScAIP, MACE and Egret checkpoints, read from the checkpoints and checked against the official FAIRChem docs. A `task` a known checkpoint does not support now raises an error before the run (MACE would otherwise silently fall back to its last head); checkpoints not in the table are accepted with a "no sanity check" warning.

### Fixed
- NWChem: building the input no longer fails when no NWChem binary is on `PATH` (the run itself reports the missing command).
- UMA: predictors were loaded with merged MoLE experts (`merge_mole=True`) and cached by model path only, so a later system with a different composition reused weights merged for the first one. Merging is now off.
- ML potentials that ignore `charge`/`mult` now warn on charged or open-shell steps instead of silently computing a neutral singlet: MACE models without charge/spin embeddings (MACE-OFF, MACE-MP, Egret-1, …; detected from the loaded model, also for local files) and UMA/FAIRChem with a `task` other than `"omol"`.
- Tutorial 3: the S1 optimisation step read its own orbitals (`read_orbitals: "2"`).
- Energetic summary table: the columns hold absolute E, E+ZPVE, H and G, not differences; headers no longer say ∆ (and "Boltzmann" is spelled right).


## [1.2.2] - 2026-11-10

### Added
- **Releases published to PyPI from GitHub**: publishing a GitHub Release (tag on `main`, e.g. `1.2.2`) runs `.github/workflows/release.yml`, which builds sdist and wheel, checks that the built version is the tag and uploads them with PyPI Trusted Publishing. Each file on PyPI carries an attestation linking it to the repository, tag and workflow run. The PyPI page now links the Changelog, Releases and Issues.
- **Continuous integration** (`.github/workflows/ci.yml`, on PRs and pushes to `bleed`/`main`): tests on the newest dependencies (Python 3.12 and 3.14) and on the oldest allowed ones, resolution of every extra on Python 3.12–3.14, wheel build + installation in a clean environment + `enan_check`.
- `docs` and `dev` extras (`pip install -e ".[dev]"`).
- **`dispersion` protocol keyword**: empirical dispersion correction (`D2`, `D3ZERO`, `D3BJ`, `D4`, `PFD`; aliases such as `GD3BJ` or `D3(BJ)` accepted) kept separate from the functional, so the same name works for ORCA, Gaussian and NWChem, each driver writing it in its own syntax. The protocol fails to load when the engine does not support the correction, for ML potentials and `tblite`, when the functional already contains one, or when `add_input` also requests it. Exposed in the Protocol Wizard.
- **Parallel QM jobs (`cpu_per_job`)**: new protocol keyword giving the CPUs of each QM job. When it is lower than `-cpu`, `-cpu // cpu_per_job` conformers are calculated at the same time (e.g. `-cpu 32`, `"cpu_per_job": 8` → four 8-core jobs); unset, jobs run one at a time on all `-cpu` cores. ML calculators always run one at a time. Exposed in the Protocol Wizard (*Parallel Execution* section; a blank field keeps the default of one job at a time), where steps that set it are marked `[N CPU/job]` in the step list.
- **ORCA `nprocs_group`**: the `%pal` block now sets `nprocs_group` to the largest proper divisor of the job's cores (`%pal nprocs 8 nprocs_group 4 end`), so ORCA ≥ 5 runs independent sub-tasks (e.g. numerical frequencies) in groups. Skipped when the divisor is 1, when `add_input` already sets it, or when `ORCAVERSION` < 5.
- **User templates in the Protocol Wizard**: protocols saved as `.json` in `~/.ensemble_analyzer/template/` (or `ENAN_TEMPLATES_DIR`) appear under *User Templates* next to the built-in *System Templates*. The folder layout is free (sub-folders and symlinked group folders are shown as sub-sections), and the new *Save as template* button stores the current protocol there.

### Changed
- **Packaging**: the version comes from the git tag (setuptools-scm, no more version bumps in `pyproject.toml`); SPDX license metadata (`license = "MIT"`); no upper bound on `requires-python` (it made pip fall back to old EnAn releases on newer Pythons); dependency lower bounds set to the oldest versions the test suite passes with (numpy 2.0, scipy 1.13, matplotlib 3.9, scikit-learn 1.5, ase 3.23, numba 0.60, sella 2.3.5) instead of the latest releases.
- **`prism_pruner` is now optional** (`pip install "ensemble-analyzer[prism]"`, included in `[all]`): it is only needed for `prune_method: "prism"`/`"prism_rotcorr"` (the default `rotconst` does not use it) and it is the only dependency not available on conda-forge. A run whose protocol uses PRISM without it stops at start-up with the install command, before any calculation; `enan_check` reports it as optional.
- **ML extras**: one extra per backend (`tblite`, `aimnet`, `uma`/`fairchem`, `mace`, `skala`, without an explicit `torch`); `[ml]` (alias `[all]`) installs all of them except `mace-torch`, whose runtime dependencies are included: add MACE with `pip install --no-deps mace-torch`. `enan_check` reports the e3nn version used by MACE and suggests the right install command.
- **ORCA TD-DFT single points follow the ground state** (`%tddft … iroot 0 end`): the energy of spectra steps is E(SCF) + dispersion, as for Gaussian and NWChem. Excited-state optimisations (`opt` or `Opt` in `add_input`) and an explicit `iroot` in `add_input` keep the energy of the followed root.
- **ORCA `dosoc true`**: the SOC-corrected UV/ECD tables are used when present (valid within the computed roots; each triplet contributes three sublevels).

### Fixed
- **`[ml]` and `[all]` could not be installed** on any Python version: `mace-torch` pins `e3nn==0.4.4`, `fairchem-core` requires `e3nn>=0.5`.
- **MACE with e3nn ≥ 0.5** (environments shared with UMA/FAIRChem): the compatibility patch looked for the wrong state key, so models saved with e3nn 0.4.4 (e.g. MACE-OFF23) failed to load, and newer e3nn modules miss attributes set in their constructors. Models are now loaded and rebuilt for the installed e3nn (MACE-OFF23 on H₂O: −2081.116421 eV vs −2081.116397 eV with e3nn 0.4.4).
- Package metadata no longer claims `Typing :: Typed` (no `py.typed` is shipped); `enan_check` also checks `textual`.
- **ORCA TD-DFT energies**: ORCA writes the energy of the followed root (E(SCF) + DE(CIS) + dispersion) as `FINAL SINGLE POINT ENERGY`, so TD-DFT steps used S1 energies for Boltzmann populations, spectra weights and pruning. The parser now returns the ground-state energy (dispersion included), also for outputs computed before this release. Re-parse ORCA TD-DFT steps of existing runs, or use `read_population` from a ground-state step.
- **ORCA 5 UV/ECD energies**: the cm⁻¹ → eV conversion was inverted (transitions at ~1e-9 eV).
- **ORCA TD-DFT tables** are found by their title line and read by row layout (eV for ORCA ≥ 6, cm⁻¹ for older versions): a missing table no longer makes the parser read the whole file, velocity-gauge tables are never used, and unknown or pre-5 ORCA versions no longer raise `KeyError`.
- **NWChem `nroots` and `read_orbitals` had no effect** (the settings lived in a method the calculator never used): TD-DFT single points now run `task tddft energy` (`cis` with `tda`, `rpa` otherwise), and `read_orbitals` reads the MO vectors of the referenced step (the path pointed to the current step and to a wrong file name).
- **ML/ASE frequencies: translations and rotations are now projected out of the Hessian** (`mode_analysis.project_hessian`). The ASE calculators (`aimnet`, `uma`, `fairchem`, `mace`, `skala`, `tblite`) now return exactly 3N−6 (3N−5 for linear molecules) frequencies and normal modes, like ORCA and Gaussian. Before, the 6 rigid-body modes came out as spurious small real or imaginary frequencies (up to tens of cm⁻¹) and the real ones entered the qRRHO as very soft vibrations, lowering G by roughly 0.4–1.4 kcal/mol each. IR intensities are mapped onto the projected modes through the squared mode overlaps. Frequencies stored in checkpoints from earlier versions are not corrected: recompute ML frequency steps.
- **Automatic cluster detection (#3)**: the silhouette search now scans k = 2 … 0.8·N (capped at N−1) instead of starting at 10% of the ensemble, so small numbers of conformer families are found; `ClusteringConfig.min_k`/`max_k_fraction`/`max_k` are honoured again. When the clusters are used for pruning (`cluster: true`) a separate floor keeps at least ⌈0.1·N⌉ clusters, and the log reports both the optimal and the used k. Clustering now needs 30 active conformers (was 50). The protocol wizard field for `cluster` takes `true` (automatic k; `auto`/`yes` also accepted), `false` (off) or a number of clusters ≥ 2, and shows existing values in the same form; values below 2 are saved as off.
- **Faster clustering**: the distance matrix for the silhouette score is computed once, k values are evaluated in parallel for ensembles of ≥ 1000 conformers (`-cpu` workers, joblib), wide k ranges use an adaptive grid, the best labels are reused instead of refitting KMeans, the EDM eigenvalue features are vectorised, and `enan_clustering` no longer runs the search twice (new `-cpu` option). `execute_PCA` now returns `False` when the PCA itself fails.


## [1.2.1] - 2026-10-27

### Fixed
- **Gaussian normal modes**: frequencies, IR intensities and normal modes of Gaussian outputs are now read by the shared vibrational-analysis parsers (`parsers/vibrations.py`), also used for ORCA.


## [1.2] - 2026-10-26

### Added
- **PRISM Pruner backend** (`prism_pruner` is a core dependency): new protocol keyword `prune_method` (`rotconst` default | `prism` | `prism_rotcorr`) with `prism_max_rmsd`, `prism_max_dev`, `prism_moi`, `prism_moi_dev`, `prism_timeout`. Exposed in the Protocol Wizard and checked by `enan_check`. EnAn pre-sorts by energy (works around a re-sorting issue in `prism_pruner` 0.1.2 that can drop a unique conformer) and always retains the lowest-energy member of a duplicate pair. The moment-of-inertia stage is opt-in (`prism_moi: false` by default).
- `Criterion` column in the duplicate-removal log table.
- **`task` protocol keyword**: selects the level of theory of multi-task ML models — FAIRChem `task_name` for `uma`/`fairchem` (default `omol`), `head` for multi-head `mace` models (default: model head). Setting it with `aimnet` raises an error at protocol load. Also exposed in the Protocol Wizard.
- **Python API** (`ensemble_analyzer.api`): `run()`, `load_ensemble()` and `save_ensemble()` to drive a calculation from Python instead of the command line; `run()` returns an `EnsembleResult`.
- `enan_get_energies`: choice of the low-frequency model (`-m/--model grimme|truhlar`) and rotational symmetry number (`-s/--sigma`).

### Changed
- **Supported Python: 3.12 – 3.14** (`requires-python = ">=3.12,<3.15"`). Python 3.11 is no longer supported (`prism_pruner` requires ≥ 3.12); 3.14 is newly supported. Upper bound kept below 3.15 because PyTorch and TBLite publish no 3.15 wheels yet. On 3.14 the `skala` extra resolves to `skala` 2026.8 (2026.9 declares `<3.14`). ReadTheDocs build moved to Ubuntu 24.04 / Python 3.12.
- Hydrogen atoms are now excluded by default from PCA and RMSD; `-incl-H/--include-H` replaces `-no-H/--exclude-H`.

### Fixed
- Distance-matrix eigenvalues (clustering features and logged duplicate metric) are now computed with `numpy.linalg.eigvalsh` and sorted; `numpy.linalg.eig` returned them in arbitrary order, so feature columns did not correspond across conformers.
- Clustering uses `scipy.spatial.distance.cdist` instead of `scipy.spatial.distance_matrix` (deprecated in SciPy 1.18, removed in 1.20).
- `theory.md`: the distance matrix uses plain (not squared) distances; logged metric renamed `λ(D) RMSD [Å]`.
- Ensembles whose `.xyz` comment lines hold no energy are loaded without energies, with a warning, instead of failing.
- TS search: imaginary modes are checked again after the re-optimisation of a displaced geometry.
- Removed undocumented `-t` / `--threshold`, `--interest-vibro`, and `--interest-electro` CLI arguments from `_parser_arguments.py`.
- Synchronized missing protocol parameters (`fmax`, `maxiter`, `maxstep`, `validators`, `nroots`, `tda`, `read_population`) in `protocol.md`.


## [1.1] - 2026-07-22

### Added
- **Transition State (TS) Optimizer & Mode Validation**: Automated fragment-based localization of imaginary frequencies to validate transition states. Includes automatic displacement along spurious imaginary modes and subsequent re-optimization.
- **TD-DFT Support**: Added full support for time-dependent density functional theory (TD-DFT) calculations, including Tamm-Dancoff Approximation (TDA) control (`tda`) and configuration of the number of excited roots (`nroots`).
- **More ML potentials**: UMA, FairChem, MACE and Skala calculators, each with its own install extra (`uma`, `fairchem`, `mace`, `skala`; `all` installs every extra).
- **Output validators** (`validators` protocol keyword): regex checks on the QM output, each with an expected value and a threshold.
- **New Protocol Wizard** (`enan_protocol_wizard`): full-screen text interface with step editor, built-in templates and summary, replacing the previous question-by-question wizard.
- **ML Potentials Support**: AIMNet and tblite (GFN-xTB) via the ASE calculator wrapper.