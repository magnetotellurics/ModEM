# Validation of `develop-fixes`

`develop-fixes` is upstream `develop` (`0ee63a02`) plus the 13 commits of the PR. Each run
builds both trees with one toolchain, and runs the same checks on each.
- **fixed:** this branch.
- **pristine:** unmodified `develop`, or a baseline that has only one fix.

The MPI runs use 3 processes. Local paths in the tables are shown as `<dev>/`.

| Table | Toolchain | Compared against | Result |
|---|---|---|---|
| [`gnu.tsv`](gnu.tsv) | gfortran + OpenMPI (WSL) | unmodified `develop` | 54 PASS, 6 FAIL, see note 1 |
| [`intel.tsv`](intel.tsv) | ifx + Intel MPI (Windows) | unmodified `develop` | 30 PASS, 24 FAIL, see note 2 |
| [`intel_baseline.tsv`](intel_baseline.tsv) | ifx + Intel MPI (Windows) | `develop` + only the #3 fix (`cad962ee`) | **54 PASS, 0 FAIL** |
| [`gnu_adjmat.tsv`](gnu_adjmat.tsv), [`intel_adjmat.tsv`](intel_adjmat.tsv), [`intel_baseline_adjmat.tsv`](intel_baseline_adjmat.tsv) | the `-A J, Q, L, P, S` and `-g` matrices of the fixed builds | — | 54 PASS, 6 INFO, 0 FAIL each |

Notes:
1. The 6 gnu FAILs come from a test gate that was set too tight. The checks themselves passed. The table predates the fix to that gate. The rows are `regress * cyl10`:
   - They compare a LOG10 copy of the cylinder model, fixed build against unmodified `develop`. The gate assumed #4 moves the data by about 1e-8.
   - It moves them by up to 2.9e-5. The model error is only about 1e-8, but it changes the solver's iterations.
   - The check that matters is the fixed LOG10 run against the fixed LOGE run. Those give identical data (difference 0). The ifx runs use the corrected gate.
2. Unmodified `develop` does not compile with ifx (#3, error #6645 in `modelParam_IO_Binary.f90`). Every comparison with it therefore fails. `intel_baseline.tsv` repeats the ifx run against `develop` with only #3 fixed.

Stages, in each table's `stage` column:
- **build:** MF, SP and SP2, Cartesian, serial and MPI, plus a spherical SP2 build.
- **regress:** `-F` on a halfspace and the cylinder model. The data and `.esoln` must be byte-identical to the comparison tree, and MPI must be byte-identical to serial. The LOG10 copy of the cylinder (#4) must give the same data as the LOGE model.
- **nest (#1, #2):** the cylinder nested in its own E solution reproduces that solution.
- **nml (#6, #7, #9):** the `-N` template runs as written, and gives the same data as a run without it.
- **M (#10):** MPI `-M` equals serial `-M`.
- **S (#13):** `-S` runs to the end, and MPI equals serial.
- **mix (#8):** in MT + TIDE data, a TIDE transmitter without a `.source` file gets a zero field, and the MT data equal the MT-only run.
- **adj:** the symmetry matrices; MF `-A J` (#14).

Rows marked INFO record how the comparison tree behaved, without a gate. On ifx (`intel_baseline.tsv`), unmodified `develop` + #3 shows:

| Bug | What happens without the fix |
|---|---|
| #2 | nesting crashes (access violation), serial and MPI |
| #13 | serial `-S` crashes at cleanup |
| #6, #7, #9 | `-N` stops at `&settings` |
| #10 | MPI `-M` differs from serial by relative 1 |
| #8 | the TIDE field is nonzero (4.7e-5 serial, 1.2e-6 MPI) |
| #14 | MF `-A J` asymmetry is 2.97e-3; the fixed build gives 3.8e-6 |
