# ORCA 7 parser check

Inputs and ORCA 7.0.0 outputs used to verify whether the ORCA parsers of EnAn (`parsers/orca.py`, `_nmr/parsing.py`)
and FROGChem (`frogchem/orca_parser/`) still work on ORCA 7 outputs.

```bash
ORCA=/path/to/orca7/orca ./run_all.sh
```

All inputs run serially (no `%pal` block).
`10_scf_not_converged` is expected to FAIL.

## enan/

| Input | What it checks |
|---|---|
| 01_methyloxirane_opt_freq_vcd | E, geometry, opt converged, rot. constants, dipole, freq, IR, VCD, normal modes; FROGChem opt sections, SCF/D3 energy decomposition |
| 02_methyloxirane_td_iroot0 | UV + ECD tables (eV layout), ground-state energy with `iroot 0` |
| 03_methyloxirane_td_iroot1 | energy of root 1: `parse_energy` must subtract `DE(CIS)` |
| 04_h2cs_td_soc | `SOC CORRECTED` UV/ECD tables, `E(SOC CIS)`; FROGChem triplets + SOCME |
| 05_fluoroethane_nmr | shieldings + J couplings (H, C, F), same molecule/atom order as `test/parsers/data/nmr/orca_A.out` |
| 06_hcn_hnc_optts_freq | OptTS convergence, one imaginary frequency |
| 07_h2co_deltascf | ΔSCF: `<S**2>`, NEL/Mult, `deltascf_status` |
| 08_h2co_uks_tddft | `parse_excited_states` (unrestricted, `Na -> Ma` transitions) |
| 09_nh3_neb_ts | NEB-TS: FROGChem `parse_neb_interp` on `09_nh3_neb_ts.interp`, final TS |
| 10_scf_not_converged | `SCF NOT CONVERGED` / missing `ORCA TERMINATED NORMALLY` |

## FROGChem

The FROGChem twins (same inputs as its ORCA 6.1.1 references) live in FROGChem
`tests/data/orca7/`, checked by `tests/unit/test_orca7.py`.

## Results (ORCA 7.0.0 vs 6.0.0, same inputs)

Same quantities and shapes, numerical differences only (energies ~1e-5 Eh, frequencies < 0.2 cm-1):
the ORCA 6 layout is used for ORCA 7. Checked by `test/parsers/test_orca7_outputs.py`.
