# paraest — notes for Claude Code sessions

Parameter fitting (Fortran) for thermodynamic models: GCA, SRK, PR and RK-PR,
all through the THERMO interface of thermopack. README.txt documents the
input format, the cases and the history; read it before changing input or
output.

## Rules
- Chat in Spanish; code, comments and README in English.
- Fortran style: modules only; no interfaces, pointers or derived types.
  It must build and run with ifx and gfortran.
- Generated files must never be edited by hand. They are
  `src/models/rkpr.f90`, `src/models/thermopack.f90`,
  `src/equilibrium/gc3_flash.f90` and `src/equilibrium/gcsle.f90`. Change
  `tools/port_rkpr.py`, `tools/port_gc3.py` or `tools/port_gcsle.py` and
  regenerate (`python3 tools/port_*.py`). The original sources are in
  `../GC3/src` and the TPfractionFlash and RKPR folders; they are read only.
- Do not modify the user's source files in Drive or Dropbox (read only).
- Experimental data must be authentic, with its reference in the title of
  each data set.
- Commit or push only when the user asks. Never commit or stash the user's
  working files: `paraest.dat`, `Archivos/Agua.txt`, `paraest.cfg`,
  `paraest.parmol.dat`, `paraest.v114.dat`.
- Commit messages in Spanish (as in the git history).

## Build and test
- `make` (ifx, -O3) builds `paraest.x`. `make FC=gfortran` builds with
  gfortran. `make debug` and `make debug FC=gfortran` build
  `debug.paraest.x` with run-time checks and FPE traps.
- Regression: `tests/regression.sh ./paraest.x [TOL] [cases...]`. It runs in
  `tests/tmp/<case>/` and compares with `tests/cases/<case>/reference/`
  (graficos.csv, paraest.out, tables.csv). The references are ifx results;
  to update them, copy those three files from `tests/tmp/<case>/`.
- Known gfortran differences: the ill-conditioned fits differ, with SSQ
  within ~4% of ifx. They are co2-phenols-fit, n-alkanes-fit-dc/-g/-g-penaliz/-g-pso,
  rkpr-pure-fit-tcpc, co2-water-*-fit and meoh-water-*-fit*.
- Workflow for a change: rebuild with both compilers, run the regression
  with both, and run the debug builds on the affected cases.

## Fitting conventions (user)
- Global weights (lines 1-5 of paraest.dat):
  - W1 (psat) 2.5; W2 (P) 1; W3 (T) 3;
  - W4-W7 (x, y; binary and ternary) 0.3;
  - W11 (V^E) 0.01; W12 (H^E) 0.1-0.03.
  - The phase equilibrium dominates; excess properties only need to be
    qualitative.
- When the data include H^E, keep k_ij(T) (k_inf, k', T*) even if k' ends at
  its bound. Start from k' = 0 and T* = 300 K, which gives the same result
  with both compilers.
- Critical points: implicit criterion. dlnf1/dz1 and d2lnf1/dz1^2 must be 0
  at the experimental point (computing the critical point is too costly).
  Weights are z1/ln(Pc) and z1^2/ln(Pc).
- delta1 (RK-PR) is a pure-component parameter: fit it with pure data
  (vapor pressure + liquid or solid volume, rkpr-pure-fit), not in mixture
  fits.

## State (2026-11-30)
- Done and pushed (commit d9d0a81):
  - SRK and PR through the RK-PR package;
  - MeOH + H2O with V^E and H^E (RK-PR, SRK and PR);
  - CO2 + H2O with the GCA and the three cubics;
  - bugs of the originals fixed in the port scripts (see their headers and
    README "Layout").
- Then: delta1 removed from meoh-water-rkpr-fit and
  -vehe (pure-component parameter), with new references.

## Next steps (wait for the user)
1. **New GC3:** the user fixed the removal of duplicate phases. When it is
   in `../GC3/src`:
   - update the version in `tools/port_gc3.py` and regenerate;
   - check whether the `indF(:NFM)` patch is still needed (the script stops
     if the text it replaces is gone);
   - rerun the regression with both compilers.
2. GCSLE options 1 and 2; solids stay in GCSLE, not in GC3Flash (user
   decision).
3. New versions of thermopack and RKPR: same procedure through
   `port_rkpr.py`. The user is fixing DELTAnder (dot_product over all 30
   elements) in their own originals; the port patch may then stop matching.
4. Data type for mixture density.
