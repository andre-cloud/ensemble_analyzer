# g-xTB and its excited states (QE-g-xTB, Δg-xTB)

EnAn runs g-xTB through the `xtb` binary with the calculator `gxtb`: ground-state
single points, optimisations and frequencies, plus the two excited-state models of
Bädorf *et al.* for TADF / INVEST emitters:

- **QE-g-xTB** (`qe` key): S1, T1 and ΔE_ST from single points of the N+1 or N−1
  doublet (orbital energies of a quasi-exciton), the model recommended by the paper;
- **Δg-xTB** (`deltascf` key with `calculator: gxtb`): ΔSCF with the maximum overlap
  method (MOM), S1 and T1 from a window of HOMO−n → LUMO+m excitations.

> B. Bädorf, J. A. Campos Gonzalez Angulo, A. Hansen, A. Aspuru-Guzik, S. Grimme,
> T. Froitzheim, *Bright emitters, light computations: Screening TADF and INVEST
> emitters by excited-state extended general tight binding*, ChemRxiv 2026,
> doi:10.26434/chemrxiv.15013339 (`ensemble_analyzer --cite` prints the BibTeX).

## Installation

EnAn does not ship g-xTB. It calls the binary given by `GXTBCOMMAND` (a path, or a
command with arguments), otherwise `xtb_ST-gxtb` or `xtb` found on `PATH`; the
parameter file is read from `gxtbPARAM`. **Updating g-xTB means pointing these
variables to the new files**: no change to EnAn is needed.

| Binary | Provides | Where |
| --- | --- | --- |
| `xtb_ST-gxtb` (SI of the paper, Linux x86-64) | g-xTB with `--mom` (Δg-xTB) and the parameters of the paper (`gxtb-030926-release.toml`) | `gxtb_binary/` of [grimme-lab/SI-OLEDgxtb](https://github.com/grimme-lab/SI-OLEDgxtb) |
| public g-xTB (`xtb` 6.7.1, Linux and macOS arm64) | ground state, `--spinpol` (QE), gradients; **no** `--mom` | releases of [grimme-lab/g-xtb](https://github.com/grimme-lab/g-xtb) |

```bash
export GXTBCOMMAND=/path/to/xtb_ST-gxtb
export gxtbPARAM=/path/to/gxtb-030926-release.toml
enan_check          # section "g-xTB Configuration"
```

The SI binary and outputs are distributed under CC BY-NC-SA 4.0: install them
yourself, EnAn does not redistribute them.

**Production runs use the native Linux binary** (cluster, workstation). On macOS the
SI binary (Linux ELF) can be run for local tests only through a Docker wrapper
(`docker run --platform linux/amd64 … xtb_ST-gxtb "$@"`, emulated and slow);
`enan_check` warns when `GXTBCOMMAND` is such a wrapper. QE and ground-state runs
also work natively on macOS with the public binary, whose parameters differ from the
paper's.

## Calculator `gxtb`

```json
{"0": {"calculator": "gxtb", "functional": "g-xTB", "opt": true, "freq": true}}
```

- energy and gradient from the binary (`--grad`), optimisation (LBFGS / Sella) and
  numerical frequencies through ASE, as for the other ML / tight-binding calculators;
- each conformer runs in `conf_<n>/protocol_<k>/gxtb`, with `OMP_NUM_THREADS` = CPUs of
  the job; `cpu_per_job` runs several conformers at once (separate processes);
- `charge` and `mult` as usual (`mult` > 1: unrestricted, `--spinpol`);
- no implicit solvation (the binary has none for these models): a `solvent` is an error;
- `basis` and `dispersion` are not used (g-xTB includes its own dispersion).

### Tuned exchange: AX / FX variants

The `functional` selects the variant of the paper (a copy of the parameter file
with a modified `[exchange]` section is written in the calculation folder):

| `functional` | `[exchange]` |
| --- | --- |
| `g-xTB` | unchanged (`frscale = 0.15`, `omega = 0.2`, `lrscale = 0.85`) |
| `AX120-g-xTB` | `frscale = 0.12`, `lrscale = 0.88` |
| `FX250-g-xTB` | `omega = 0.25` |

`AXnnn` sets `frscale = nnn/1000`, `FXnnn` sets `omega = nnn/1000`. They need
`gxtbPARAM`.

## QE-g-xTB (`qe`)

```json
{"1": {"calculator": "gxtb", "functional": "g-xTB", "qe": {}}}
```

For a closed-shell molecule (`mult` 1) two unrestricted doublet single points are run
in `conf_<n>/protocol_<k>/qe/{n+1,n-1}` (charge − 1 and + 1, `--spinpol`):

| Reference | E(S0) | S1 | T1 | ΔE_ST |
| --- | --- | --- | --- | --- |
| N+1 (anion) | E − ε^α_H | ε^α_H − ε^α_H−1 | ε^α_H − ε^β_H | ε^β_H − ε^α_H−1 |
| N−1 (cation) | E + ε^β_L | ε^β_L+1 − ε^β_L | ε^α_L − ε^β_L | ε^β_L+1 − ε^α_L |

The singlet is the broken-symmetry one, as in the paper. Options:

| Key | Default | Meaning |
| --- | --- | --- |
| `reference` | `"mixed"` | `"n+1"`, `"n-1"` or `"mixed"`: N+1, unless ΔE_ST(N−1) is lower by more than `switch_ev` |
| `switch_ev` | `0.2` | threshold of the mixed rule (eV) |
| `classify` | `[-0.05, 0.05]` | ΔE_ST bounds (eV) of the classes N (inverted), NZ (near zero), P (positive) |
| `population_from` | `null` | step whose populations weight the averages; default: closest earlier step computed for every conformer, otherwise the QE S0 energies |

If one reference fails, the other is used (logged); if both fail the conformer is
deactivated. The step energy is E(S0) (N+1 if available), so pruning and
populations keep working; thermochemical corrections are copied from the previous
step. `qe` steps are single points (no gradient for S1 / T1).

At the end of the step EnAn prints, per conformer, the reference used, S1, T1,
ΔE_ST of both references and the class, then the Boltzmann-averaged S1 / T1 / ΔE_ST
and the class counts, and writes `qe_summary_protocol_<k>.json`.

## Δg-xTB (`deltascf` with `calculator: gxtb`)

```json
{"2": {"calculator": "gxtb", "functional": "g-xTB", "deltascf": {}}}
```

Needs `xtb_ST-gxtb` (MOM). For a closed-shell molecule (`mult` 1):

1. S0: restricted ground state; its orbitals (`xtbrestart`) start every MOM run;
2. for each excitation HOMO−n → LUMO+m of the window: open-shell singlet
   (α → α, `.UHF` 0, broken symmetry) and triplet (β → α, `.UHF` 2);
3. runs that collapse are rejected (gap to S0 below `min_gap_ev`, `<S²>` < 0.2 for the
   singlet); S1 and T1 are the lowest accepted states, possibly from different
   excitations; ΔE_ST = E(S1, BS) − E(T1).

| Key | gxtb default | Meaning |
| --- | --- | --- |
| `excitation` | `"auto"` = `"window:2x2"` | `"window:NxM"` (HOMO−N+1..HOMO → LUMO..LUMO+M−1), `"HOMO-n->LUMO+m"` or `"inherit"` |
| `spin_purify` | `false` | step energy = Yamaguchi singlet (triplet of the same excitation) instead of the broken-symmetry S1 |
| `min_gap_ev` | `0.1` | minimum S1 − S0 / T1 − S0 gap (eV) |

`read_orbitals`, `alphaconf`/`betaconf` and `mult` ≠ 1 are rejected (for T1 alone use
a plain `gxtb` step with `mult` 3). Results go to `conf_<n>/protocol_<k>/deltascf`
(`excitation.json` with E(S0), E(S1, BS), E(T1), ΔE_ST, `<S²>`) and to the same
summary table as QE (`deltascf_summary_protocol_<k>.json`).

With `opt` / `freq` the S1 determinant is followed by the ASE optimiser (gradient of
the MOM run); S0, S1 and T1 are then recomputed at the final geometry and the
collapse checks repeated. The paper did not validate g-xTB excited-state geometries
(its adiabatic sets used DFT geometries).

## Example: TADF / INVEST screening

```json
{
  "0": {"calculator": "gxtb", "functional": "g-xTB", "opt": true},
  "1": {"calculator": "gxtb", "functional": "g-xTB", "qe": {}},
  "2": {"calculator": "gxtb", "functional": "AX120-g-xTB", "qe": {"reference": "n+1"}},
  "3": {"calculator": "gxtb", "functional": "g-xTB", "deltascf": {"excitation": "window:2x2"}}
}
```

Also available as the "TADF/INVEST screening" template of the Protocol Wizard.

## Check (formaldehyde, g-xTB geometry, `xtb_ST-gxtb`)

| Model | S1 [eV] | T1 [eV] | ΔE_ST [eV] |
| --- | --- | --- | --- |
| QE N+1 | 3.47 | 3.01 | +0.46 |
| QE N−1 | — | — | +0.34 |
| QE AX120 (N+1) | 3.87 | 3.35 | +0.52 |
| Δg-xTB HOMO→LUMO (BS) | 4.06 | 3.74 | +0.32 |

## Validation against the paper (INVEST15)

All 15 INVEST15 systems at the benchmark geometries of the SI, `xtb_ST-gxtb` with
`gxtb-030926-release.toml`: ΔE_ST of every model equals the values of the SI
(`results/raw_data.xlsx`) within 0.0001 eV, and the error statistics against the
LR-CC2 reference reproduce Fig. 4a of the paper.

| Model | MAE [eV] | ME [eV] |
| --- | --- | --- |
| QE-g-xTB (mixed) | 0.164 | −0.163 |
| QE-AX120-g-xTB | 0.083 | −0.016 |
| Δg-xTB, 2x2 window | 0.183 | −0.154 |
| ΔAX120-g-xTB, 2x2 window | 0.092 | −0.023 |

The mixed rule (N−1 when its ΔE_ST is lower than the N+1 one by more than 0.2 eV)
matches all mixed-reference values of the SI for NAH159, MR-TADF and RiBS680.

## Limits

- closed-shell molecules only (`mult` 1) for `qe` and Δg-xTB;
- no implicit solvation;
- the broken-symmetry singlet is not spin-projected unless `spin_purify` is set.
