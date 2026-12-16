# ΔSCF excited states (ORCA, NWChem)

A protocol step with the `deltascf` key optimises an excited state as a single
non-aufbau determinant (orbital-optimised DFT). EnAn takes care of the parts
that make ΔSCF fragile: the starting orbitals, the convergence strategy, the
detection of a collapse to the ground state and the spin purification.

```json
{
  "1": {"functional": "CAM-B3LYP", "basis": "def2-TZVP", "dispersion": "D4",
        "nroots": 5, "tda": true, "comment": "TD-DFT reference"},
  "2": {"functional": "CAM-B3LYP", "basis": "def2-TZVP", "dispersion": "D4",
        "read_orbitals": "1", "deltascf": {"excitation": "auto", "root": 1},
        "comment": "ΔSCF S1"}
}
```

`opt` and `freq` work as in any other step (excited-state optimisation and frequencies).

With `nroots` in the same step (ORCA ≥ 7) the step computes a **ΔSCF absorption
spectrum** instead of one state: see *ΔSCF absorption spectra (ORCA ≥ 7)* below.

With `"calculator": "gxtb"` the step runs Δg-xTB (MOM with `xtb_ST-gxtb`, window of
excitations, S1 and T1 together, no TD-DFT reference): see
[g-xTB excited states](gxtb.md).

## Options

| Key | Default | Meaning |
|-----|---------|---------|
| `excitation` | `"auto"` | `"auto"`: dominant transition of TD-DFT root `root`; `"inherit"`: excitation of a previous ΔSCF step (see below); or `"HOMO->LUMO"`, `"HOMO-n->LUMO+m"` |
| `inherit_from` | `null` | `inherit` only: source ΔSCF step (null = closest previous one with the same multiplicity) |
| `inherit_gap_tol_ev` | `1.0` | `inherit` only: warn when the gap differs more than this from a single-point source |
| `root` | `1` | TD-DFT root used by `auto`, relative to the step multiplicity (see below) |
| `spin` | `"alpha"` | spin of the excited electron for explicit excitations (`auto` reads it from the TD-DFT output) |
| `spin_purify` | `true` | spin purification, method chosen automatically (see below) |
| `doublet_branch` | `"lower"` | doublet kept after the recoupling: `"lower"` or `"upper"` |
| `cation_guess` | `true` | last attempts start from the orbitals of the cation |
| `min_gap_ev` | `0.1` | minimum ΔSCF − reference gap [eV] (collapse check) |
| `max_attempts` | `null` | limit the convergence ladder (null = all attempts) |
| `alphaconf`, `betaconf` | `null` | ORCA only: raw occupation lists, override `excitation` |

Orbital indices are never written by hand: excitations are relative labels,
translated at run time for each conformer (ORCA `alphaconf`/`betaconf`,
NWChem `swap` with the occupied orbitals read from the reference output, so
ECPs are handled).

## ΔSCF optimisation followed by single points (`inherit`)

To benchmark functionals on a ΔSCF geometry, later ΔSCF steps can reuse the
excitation resolved by an earlier one instead of running a new TD-DFT:

```json
{
  "0": {"functional": "PBE", "basis": "def2-SVP", "opt": true, "deltascf": {}},
  "1": {"functional": "PBE0", "basis": "def2-TZVP", "deltascf": {"excitation": "inherit"}},
  "2": {"functional": "CAM-B3LYP", "basis": "def2-TZVP", "deltascf": {"excitation": "inherit"}}
}
```

* The source is the closest previous ΔSCF step with the same multiplicity
  (`inherit_from` selects another one). Steps 1 and 2 both use the excitation of step 0.
* The reference of an `inherit` step is a ground-state SCF at its own level and
  geometry (guess orbitals, E(GS) for the collapse check, occupied orbitals for the
  NWChem swaps): one SCF instead of one TD-DFT.
* The resolved excitation of every ΔSCF step is stored per conformer in
  `<conf>/protocol_<n>/deltascf/excitation.json`.
* No TD-DFT identity check: the gap is logged next to the one of the source step,
  and when the source is a single point a difference larger than
  `inherit_gap_tol_ev` (default 1 eV) raises a warning, since the same label may
  point to an orbital of different character with another functional. The gap of
  an optimisation step is adiabatic and is not compared.

## Reference (#0)

Every ΔSCF step starts from a **ground-state + TD-DFT reference at the same level
of theory and geometry**, which provides the ground-state orbitals (initial
guess), E(GS) (collapse check), the composition of the TD-DFT roots (`auto`) and
their energies (state-identity check).

* `read_orbitals` pointing to an earlier TD-DFT step (`nroots`) at the same level
  (functional, basis, dispersion, solvent, charge, multiplicity): reused.
* No `read_orbitals`, or a reference at another level: the reference is computed
  for each conformer (TD-DFT, TDA, `iroot 0`).
* `read_orbitals` pointing to a non-TD-DFT step or to another ΔSCF step is an error:
  re-reading ΔSCF orbitals applies the excitation twice and collapses to S0
  (observed: `<S²>` = 0).

**Multiplicity.** ΔSCF keeps M_s: the reference is the lowest state of the step
multiplicity and roots are numbered from it.

| `mult` | Reference | `root: 1` |
|--------|-----------|-----------|
| 1 | S0 | S1 |
| 3 | T1 | T2 (T1 itself is a plain `mult: 3` step) |
| 2 | D0 | D1 |

`auto` warns when the dominant transition weighs less than 0.6: the state is
multiconfigurational and a single determinant describes it poorly.

## Convergence ladder

Attempts are tried in order until one is accepted. Orbitals always come from the
reference (or the cation), never from a failed attempt.

| # | Guess | ORCA ≥ 7 | ORCA 6.1 (or `ORCAVERSION` unset) | NWChem |
|---|-------|----------|-----------------------------------|--------|
| 1 | reference | `DeltaSCF` (freeze-and-release, the ORCA 7 default) | `DeltaSCF GMF`, `SOSCFUpdateSPOEst false` | `max_ovl` (MOM) |
| 2 | reference | `SlowConv`, `SOSCFMaxStep 0.1` | GMF, `SOSCFMaxStep 0.1` | `imom` |
| 3 | reference | GMF, `SOSCFUpdateSPOEst false` | `FreezeAndRelease SlowConv` | MOM, `damp 70 ncydp 50` |
| 4 | reference | GMF, `SOSCFMaxStep 0.1` | `FreezeAndRelease VerySlowConv`, PMOM, `SOSCFMaxStep 0.05` | MOM from the cation |
| 5 | cation | freeze-and-release, `VerySlowConv`, `SOSCFMaxStep 0.05` | GMF | IMOM from the cation, damped |
| 6 | cation | GMF | FreezeAndRelease, very slow | — |

In ORCA 7 a bare `DeltaSCF` already runs freeze-and-release (L-SR1 SOSCF, no MOM,
DIIS and TRAH off): the ORCA 7 ladder starts from it and never mixes MOM/PMOM with
freeze-and-release. On formaldehyde every ORCA 7 attempt reaches the same state
(`test/parsers/data/orca7/enan/07`, `16`). The ladder is chosen from `ORCAVERSION`;
when it is unset the ORCA 6.1 ladder is used (GMF converges on ORCA 7 too).
ORCA 6.0 (no GMF/FreezeAndRelease) uses MOM/PMOM with `SlowConv`/`VerySlowConv`;
ORCA < 6 is rejected. GMF always runs with `SOSCFUpdateSPOEst false`: with the
automatic saddle-point order an optimisation crashed (order reset to 0,
`NVecs<=0. This is a bug`). In NWChem `nodiis` made the SCF diverge and is not used.

**Acceptance.** An attempt is accepted when the run converged (ORCA exits with
code 0 also on errors: the output text is checked), the gap to the reference is
above `min_gap_ev` and, for open-shell singlets, `<S²>` ≥ 0.2. A gap closer to a
lower TD-DFT root than to the target one is reported as a possible collapse onto a
lower excited state (warning: ΔSCF and TD-DFT differ by up to ~0.4 eV).

## Spin purification

| Target determinant | Method | Extra calculations |
|--------------------|--------|--------------------|
| all unpaired electrons parallel (e.g. T2 from T1, D1 from D0 through the SOMO) | none, already pure | 0 |
| open-shell singlet (two open shells) | Yamaguchi AP: E_S = E_mix + (E_mix − E_T) `<S²>`_mix / (`<S²>`_T − `<S²>`_mix) | 1 triplet SP |
| doublet with three open shells | recoupling of the quartet and the three mixed determinants (Hait et al., *J. Chem. Phys.* **153**, 134108, 2020) | 3 SCF |
| four or more open shells | not supported: warning | 0 |

The purified energy is stored as E of the step. With `opt`, the geometry is the one
of the mixed state (no purified gradient) and the purification is done at the final
geometry; with `freq`, G = E_S + (G − E) of the mixed state.

## Validation (formaldehyde, PBE)

| | ORCA 6.1.1 | NWChem 7.3.1 |
|-|------------|--------------|
| S1 gap (def2-SVP) | 3.51 eV, `<S²>` 1.006 | 3.51 eV, `<S²>` 1.006 |
| E_S − E_mix (Yamaguchi) | +0.166 eV | +0.166 eV |
| T2 from T1 | 2.88 eV, `<S²>` 2.005 | — |
| Cation D(π→π*) recoupled doublets | 7.35 / 9.33 eV | 7.35 / 9.32 eV |
| `alphaconf` ↔ `swap` | `0,1` / `0,1,1` / `0,0,1` | `8 9` / `7 9` / `8 10` (same energies) |

Failures were forced (`MaxIter 3`) to check that the ladder moves on.
Water and formaldehyde converge at the first attempt: the ladder matters for harder
cases (strong charge transfer).

Writing `DeltaSCF` by hand in `add_input` (without the `deltascf` key) is still
possible; mixing it with the `deltascf` key is rejected.


## ΔSCF absorption spectra (ORCA ≥ 7)

ORCA 7 computes transition dipoles and oscillator strengths (dipole length)
between non-orthogonal ΔSCF states and the ground state, and its Compound
object `AutoDeltaSCF` builds a whole spectrum: initial configurations from the
ground state, one ΔSCF per configuration (freeze-and-release), one line each.
In EnAn this is a ΔSCF step **with `nroots`**, exactly as a TD-DFT step asks for
a spectrum:

```json
{
  "1": {"functional": "B3LYP", "basis": "def2-SVP", "dispersion": "D4", "opt": true, "freq": true},
  "2": {"functional": "B3LYP", "basis": "def2-TZVP", "dispersion": "D4",
        "deltascf": true, "nroots": 6, "comment": "ΔSCF UV spectrum"}
}
```

Each conformer runs one ORCA Compound job (`conf_<n>/protocol_<k>/autodscf/`); the
lines become the UV sticks of the step, Boltzmann-weighted and convoluted like a
TD-DFT spectrum (`UV_p<k>_comp.xy`, `uv_ref.dat` and the shift/FWHM fit work as
usual). **No ECD**: ΔSCF gives no rotatory strengths, so the step has no ECD record
(not a zero spectrum). The step energy is the ground-state energy of the Compound job.

| Key (in `deltascf`) | Default | Meaning |
|-----|---------|---------|
| `spin_purify` | `true` | converge a triplet for each excitation: spin-purified singlet energies **and intensities** (the mixed-spin determinant alone has about half of the singlet oscillator strength) |
| `rohf` | `false` | restricted open-shell singlets and triplets: `"functional": "HF"` only (ORCA has no ROKS) |
| `energy_interval` | `null` | every configuration up to this energy [eV], instead of `nroots` configurations |
| `gmh` | `false` | generalised Mulliken–Hush diabatic couplings (in the report, not in the spectrum) |
| `min_gap_ev` | `0.1` | lines at or below this energy are a collapse onto the ground state: dropped |
| `dup_tol_ev` | `0.001` | two lines closer than this are the same state: counted once |

`read_orbitals` may point to any earlier (non-ΔSCF) step: its ground-state orbitals
start the Compound job. The single-state options (`excitation`, `root`, `spin`,
`alphaconf`, `betaconf`, `inherit_from`, …) are rejected with `nroots`; so are
`opt`/`freq` (the spectrum is a single point) and an open-shell ground state.
NWChem and g-xTB have no ΔSCF transition dipoles: with them `nroots` is an error.

**Checks.** The whole table is read and the run fails loudly when it is missing.
Excited-state steps run with `ConvForced false`, `IgnoreConv true`: a step that did
not converge (or, with spin purification, whose triplet partner did not) does not
stop the conformer, its line is dropped and reported. Every dropped line is logged.
At the end of the step a table lists, for each conformer, the lowest singlet, the
brightest line and the highest kept energy. Everything is also in
`autodscf_summary_protocol_<k>.json` and in `autodscf/states.json` per conformer.

**Implicit solvent.** Each excited state is solvated at equilibrium (state-specific
CPCM), not with the non-equilibrium response of a vertical absorption: energies are
slightly red-shifted (formaldehyde, CPCM(water): +0.04 eV on S1, −0.02 eV on the
8.2 eV line, compared with the gas phase). EnAn warns when the step has a solvent.

**Cost.** One SCF per line, two with spin purification (ROHF: two, singlet and
triplet), per conformer: the log prints the count when the protocol is read.

**Checked with ORCA 7.0.0** (formaldehyde, B3LYP/def2-SVP, `test/parsers/data/orca7/enan/11`–`18`):

| | S1 n→π* [eV] (f) | bright line [eV] (f) |
|---|---|---|
| TD-DFT | 4.007 (0.000) | 8.190 (0.142) |
| ΔSCF, mixed-spin | 3.500 (0.000) | 8.017 (0.106) |
| ΔSCF, spin-purified | 3.662 (0.000) | 8.209 (0.218) |

The oscillator strengths do not depend on the position of the molecule (dipoles
about the centre of mass: the same run translated by 10 Å gives the same lines).
The Compound input every step writes restates geometry, charge and multiplicity
(a step without them inherits the triplet multiplicity of the previous one) and
uses `KeepInts`, needed by the transition-dipole evaluation.
