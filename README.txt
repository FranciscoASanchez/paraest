paraest — Parameter fitting of thermodynamic models (GCA-EoS, RK-PR)
=============================================================

Build
-----
    make                  with Intel ifx (default)
    make FC=gfortran      with GNU gfortran
    make debug            build with run-time checks -> debug.paraest.x
    make clean            remove objects and executables

Before using ifx, load the Intel environment:
    source /opt/intel/oneapi/setvars.sh

Run
---
    ./paraest.x           reads paraest.dat and the database FOR010-FOR015.DAT
                          from the current directory

Model and parameters in paraest.dat (since 2026-11-26)
------------------------------------------------------
The line after the weights is "NC NSIG" (before: "NC NG NGA NSIG"). After
the vapor-pressure data comes the model, followed by what ReadParameters
of thermopack reads for it, as in the flash programs:

    model                               1: GCA, 2: SRK, 3: PR, 4: RK-PR
  model 1:
    NG  NGA
    (PARGR block, below)
    (PARMOL block, below)
  models 2, 3, 4: what readcomp of RKPR reads:
    NComb  Tdep                         0: van der Waals; Tdep 1: k(T)
    name  j                             for each component; j = 0: next line
    Tc Pc omega vc Zrat  (j = 0)          is Tc/K Pc/bar omega vc/(L/mol)
    ac b delta1 k        (j = 1)          Zrat; j = 1: ac/(bar L2/mol2)
    M c A B C D E F G                     b/(L/mol) delta1 k
    NownIJ
    i j l_ij k_ij k'_ij T*_ij           NownIJ lines (Tdep = 0: i j l_ij k_ij)
  Then, for any model, the melting block (below).

SRK and PR (models 2 and 3, since 2026-11-29) are the RK-PR package with
delta1 fixed (1 and 1 + sqrt(2), whatever the input line says) and Soave's
alpha function, a(T) = ac [1 + k (1 - sqrt(Tr))]^2, in place of RK-PR's
a(T) = ac [3/(2 + Tr)]^k. With input j = 0, k = m(omega): 0.48 + 1.574 w -
0.176 w^2 (SRK) or 0.37464 + 1.54226 w - 0.26992 w^2 (PR, 1976), as in the
cubic package CEOS; vc and Zrat are not used. With j = 1, k is m. Everything
else (data, fitted parameters, options) is as for RK-PR, except that delta1
is not a fitted parameter (the list starts "NTc NPc Nk Nkij Nlij"). The
changes to the RK-PR package and thermopack are made by tools/port_rkpr.py.
Examples: tests/cases/meoh-water-srk (predictions with the SRK parameters of
GPECIN.MeOH + H2O SRK.txt, PROSCIBA 2023; methanol read with j = 0) and
tests/cases/meoh-water-pr-fit (PR: k of water, k_ij and l_ij fitted to the
vapor pressure of water and the VLE). The vapor pressures agree with an
independent calculation (Python) to all printed digits.

With the cubics (SRK, PR, RK-PR) only data calculated through THERMO can be used: pure-component
isofugacity (IOBJSAT = 50) and vapor pressure (IOBJSAT 80, 81 with molar
volume), and all the mixture data (IHEN = 0, 1, 2, 3, 5; bubble points with
the 'tpf' solver). Excess properties (src/equilibrium/excess_properties.f90,
in place of GCXS), critical points and activity coefficients (ln_gamma in
src/models/fugacity.f90, in place of GAMMA of the GCA package) go through
THERMO since 2026-11-27.
The vapor pressure is calculated by psat_pure (src/equilibrium/saturation.f90,
from GCA-cape-open, with THERMO in place of lnphi_TP); the experimental
value is the initial guess. Since 2026-11-27 also for the GCA (PSAT of the
GCA package is still used by the fit of dc).
Example: tests/cases/meoh-water-rkpr-psat (k of water fitted to its vapor
pressure, with the methanol + water data of meoh-water-rkpr).

Pure-component data lines (any model): IOBJSAT = 50 and 80: "T  P  wP";
IOBJSAT = 81 (since 2026-11-27): "T  P  v  wP  wv", with the molar volume
v in cm3/mol (that of the solid below Tfus: v_S = v_L - DVfus) and the
weights of P and v: residual wP (Pcalc - Pexp) and wv (vcalc - vexp), both
times W1, combined as the square root of their sum of squares when both
are nonzero. With wP = 0, P is only the initial guess (e.g. an extrapolated
sublimation pressure). Earlier, IOBJSAT 81 read "T  P  rho  w" (rho in
mol/cm3, unweighted).
Example: tests/cases/rkpr-pure-fit (vanillin and ethyl levulinate: delta1 = 1 + sqrt(2)
fixed, k fitted to the vapor pressure; k and delta1 fitted to the vapor
pressure and the molar volume, of the solid for vanillin and of the liquid
for ethyl levulinate; and the published parameters of ethyl levulinate).
tests/cases/rkpr-pure-fit-tcpc: the same, with the estimated Tc and Pc of
vanillin, fitted too (LM bounds lm_range_tc 0.9-1.1, lm_range_pc 0.75-1.25
in paraest.cfg). With the vapor pressure only (VAN-PR), Tc, Pc and
k are not determined: Pc ends at its bound.

RK-PR fitted parameters (since 2026-11-27): after the data sets, in the
format of those of the GCA:

    NTc NPc Ndelta Nk Nkij Nlij         (SRK, PR: NTc NPc Nk Nkij Nlij)
    components whose Tc is fitted       (only if NTc > 0; the same, one line
    ... Pc, delta1, k                    each, for Pc, delta1 and k)
    i j  i j ...                        pairs of k_ij               } only if
    T dependence of each pair:          0: k_inf; 1: k_inf, k';     } Nkij > 0
                                        2: k_inf, k', T*            }
    number of identical pairs of each   (pairs that copy its values)}
    i j  i j ...                        one line per pair with identical ones
    i j  i j ...                        pairs of l_ij               } only if
    number of identical pairs of each                               } Nlij > 0
    i j  i j ...                        one line per pair with identical ones
    initial values                      Tc/K, Pc/bar, delta1, k (in the order
                                        of the lists), then k_inf [k' [T*/K]]
                                        of each pair, then l_ij

  k_ij(T) = k_inf + k' exp(-T/T*). The pure-component parameters fitted
  are Tc, Pc and delta1 (and k), not ac and b: these follow from them, as
  readcomp does with input j = 0 (with delta1 fixed, ac and b only move the
  critical point). Tc and Pc are those of the EoS (with j = 1 input, those
  calculated from ac and b, written in paraest.out). An initial value 0 of
  Tc, Pc, delta1, k or T* takes the value read with the model. A pair
  fitted with T dependence 0 has k' = 0, whatever the input says. Fitting k'
  turns on the temperature dependence (Tdep = 1) if the input did not have
  it. The binary parameters are symmetric: (j,i) is the same parameter as
  (i,j), it need not be listed as identical, and listing both as fitted
  parameters is an error.
  Bounds (Levenberg-Marquardt) and PSO box:
    Tc, Pc       lm_range_tc, lm_range_pc (default 0.5-2 times the initial value); PSO range_tc, range_pc
    delta1       range_delta1 (default 1-6), both
    k            0.1-10; PSO range_k (times the initial value)
    k_inf, l_ij  1 - (30 to 0.2), i.e. -29 to 0.8, as 1 - k* of the GCA;
                 PSO 1 - range_kstr (-0.2 to 0.2)
    k'           -1 to 1; PSO range_kp (default -0.15 to 0.15)
    T*           0.1 min(Tc_i, Tc_j) to 2 max(Tc_i, Tc_j); PSO 0.5-2 times
                 min(Tc_i, Tc_j)
  An initial value outside its bounds widens them (with a warning).
  Example: tests/cases/meoh-water-rkpr-fit (k_ij(T) and l_ij; delta1 as read:
  delta1 is a pure-component parameter, fitted with the pure data as in
  rkpr-pure-fit; until 2026-11-30 this case also fitted delta1 of MeOH;
  ARD(P) 1.3-1.5%); tests/cases/meoh-water-rkpr-fit-vehe
  fits the same VLE together with excess volumes and enthalpies (since
  2026-11-30; the case was meoh-water-rkpr-fit-ve, VLE + V^E only):
  - V^E of Yokoyama and Uematsu (2003): only the sets at the lowest pressure
    of each isotherm (320 K and 1 atm, 400 K and 15 atm) have weight; those
    at 200 and 2000 atm are a validation. V^E bounds l_ij (with delta1 of
    MeOH fitted too, before 2026-11-30: l = 0.110 and V^E 90-600% off
    fitted to the VLE alone; l = 0.045 with V^E).
  - H^E (sheet hE of "MeOH + H2O v^E y h^E.ods", PROSCIBA 2023) of Katayama
    (Kagaku Kogaku 26, 1962, 361; 278-323 K, 1 atm) and Simonson, Bradley
    and Busey (J. Chem. Thermodyn. 19, 1987, 479; 298-523 K, up to 40 MPa).
    Weight only at room temperature (293.15 K of Katayama, 298.15 K and
    1 atm of Simonson), with the weights of the sheet; the rest is a
    validation. Two transcription errors of the sheet are corrected here
    (checked against the table of the paper copied in the same sheet):
    298.15 K and 40 MPa had the V^E column instead of H^E, and the second
    block at 523.15 K is at 40 MPa, not 20 MPa. The set at 423.15 K and
    0.7 MPa is left out: in the paper that column is at the saturation
    pressure of each mixture, and at 0.7 MPa the mixtures with x(MeOH) >=
    0.2 are vapor in the model (H^E of 4000-30000 J/mol).
    Global weights (lines 1-5 of paraest.dat) of these cases and of the
    CO2 + H2O cases: W1 (vapor pressure) 2.5; W2 (P) 1, W3 (T) 3, W4-W7
    (y, x, ternary x and y) 0.3; W11 (V^E) 0.01; W12 (H^E) 0.1 (CO2 + H2O:
    0.03). The phase equilibrium carries the fit; the excess properties
    only need to be qualitative. With W12 = 0.03 the three cubics ended at
    k' = -1, T* = 51 K, with worse VLE and H^E than with 0.1. Initial
    values k' = 0 and T* = 300 K: from k' = 0.05, T* = 400 K the RK-PR fit
    ended elsewhere with each compiler (IER 39 with ifx).
    Results (k_ij(T) and l_ij): ARD(P) of the VLE 2.2-2.3% (RK-PR; V^E at
    low pressure 11-29%),
    1.2-2.5% (SRK), 0.4-1.2% (PR); H^E at room temperature 11-15% with the
    three; the H^E at high T and P (validation) and V^E are worse (V^E of
    SRK and PR 90-830%).
  CO2 + H2O (since 2026-11-30; data of the user's file
  "CO2nuevo+H2O.paraest.entrada nueva.txt": VLE to 1500 atm, H^E of Chen et
  al. 1992, V^E of Seitz and Blencoe 1999 and critical points; of the two
  copies of the H^E set of Chen et al., the one with the rows out of order
  is left out; at 523.15 K the weight of y is 0, as in the file: the CO2-
  rich phase data of Todheide and Franck (1963) and Takenouchi and Kennedy
  (1964) disagree there):
  tests/cases/co2-water-gca-fit (GCA; initial values: the final ones of the
  fit of the older input, VLE only; from the initial values of the file the
  fit stops with IER 39 after 2 iterations): SSQ 0.77, ARD(x) 1-22%. And
  co2-water-rkpr-fit, -srk-fit, -pr-fit (CO2 of GPECIN.CO2 + H2O RK-PR.txt
  and GPECIN.CO2+MeOH SRK/PR.txt, water as in MeOH + H2O; k_ij(T) and
  l_ij; k' ends near its bound -1). With the quadratic mixing rules the
  cubics are far from the GCA (ARD(x) of the VLE 6-42%, SSQ 11-14); the
  fits are ill-conditioned (IER 39; with gfortran SSQ within 4%).

Files in the earlier format are converted with
    tools/convert_input.py --model file.dat new.dat
(the conversions below already write the new format).

GCA parameters (since 2026-11-23, as in the flash programs)
-----------------------------------------------------------
The attractive and associative parameters are read by PARGR of the GCA
package (v1.14): the groups are identified by their number in the database
(FOR010.DAT: attractive groups; FOR014.DAT: associating groups) and the
database values can be replaced by the user's ("own") values. The block goes
where the old parameter block was (after the vapor-pressure data, before the
pure-component properties); the old group-composition lines (NU, ONUASOC)
are gone.

    NownII  NownIJ                      own pure-group lines, own binary lines
    id n  id n ...  k*0                 one line per component: (group, number)
                                        pairs, 2*NG values in all (pad with
                                        zeros); the ids in increasing order
    id  Q  T*  g*  g'  g"  name         NownII lines
    i  j  k*  k'  alpha_ij  alpha_ji    NownIJ lines
  only if NGA > 0:
    NownII  NownIJ                      own associating groups, own pairs
    id n  id n ...  k*0                 one line per component, 2*NGA values
    id  sites  name                     NownII lines
    k  i  l  j  eps/R  kappa            NownIJ lines: site k of group i with
                                        site l of group j (i <= j)

A group that is not in the database: use the number of a group that the
system does not use and give all its values as own values. A group listed
with 0 groups in a component is part of the system without being in it.

The fitted parameters (the lines after the data sets) refer to the groups by
their position in the system, not by their database number: PARGR orders
the groups by increasing database number, so position 1 is the group with
the lowest number, and so on (attractive and associating groups separately).
The parameter tables of paraest.out show it in column Pos, next to the
database number (ID). The association parameters are (site, group position,
site, group position). k*, k', and the association energy and volume are
symmetric: fitting (i,j) also sets (j,i) (for the association parameters,
(k,i,l,j) also sets (l,j,k,i)), so (j,i) need not be listed as identical
(older files that do it give the same results).

Old files (all the parameters written out, groups numbered 1..NG) are
converted with
    tools/convert_input.py old.dat new.dat [directory with FOR010-FOR015]
It finds each group in FOR010 by (Q, T*), and each associating group by the
name in the comment of its composition line ("!asoc AOH": short name or
description in FOR014) or else by its association energies and volumes in
FOR015; it writes as own values what differs from the database, and tells
which groups it could not find (they take free numbers, with own values).

Pure-component properties (since 2026-11-25) are read by PARMOL of the GCA
package, right after the PARGR block, and are followed by the melting block
(independent of the model):

    nUnit                               1: pressures in atm, 0: in MPa
  for each component:
    name
    Tc  Pc  omega  Tsat  Psat  dc       dc = 0: estimated from Tc, Pc; Tsat > 0:
                                        dc is fitted to (Tsat, Psat) at every
                                        evaluation (unless dc is a fitted
                                        parameter); Tsat = 0 and omega > 0:
                                        PARMOL fits it to a point from omega
    M  c  A  B  C  D  E  F  G           molar mass, Peneloux, Passut-Danner
  melting block, for each component:
    Tfus  Pfus  DHfus  DVfus  ACpfus  BCpfus  NTSS
                                        K, atm, J/mol, cm3/mol, J/(mol K),
                                        J/(mol K2); DCpfus = ACpfus + BCpfus*T
    Ttr  DHtr                           NTSS lines (solid-solid transitions)
  The transitions go from the highest Ttr down. The solubility of solids
  (GCSLE) uses all of it; the sublimation pressure of a pure component
  (vapor-pressure data below Tfus) only ACpfus and the first transition
  (it warns otherwise).

Files with the earlier component line "Tc Pc Tsat Psat dc Tfu DHfu DCpfu
TtrSS DHss DVfu Pfu" are converted with
    tools/convert_input.py --components file.dat new.dat
(tools/convert_input.py old.dat new.dat already writes the new format).

Data sets: the title line is read with FORMAT(40A2) for 65 items, so it
takes two records: leave a blank line after it.

Options (optional file paraest.cfg in the current directory, a namelist):
    &options
      optimizer = 'pso+lm'
      penaliz   = 1.0
    /
  penaliz         residual of a point whose calculation failed (default 0:
                  the point adds nothing to the objective function, so a fit
                  can lower it by driving points into failure)
  penaliznan      residual that replaces a NaN/Inf residual (default 1)
  optimizer       'lm'     Levenberg-Marquardt (ZXSSQ), default
                  'pso'    particle swarm only (no parameter statistics)
                  'pso+lm' particle swarm, then Levenberg-Marquardt from
                           PSO points in distinct regions (see below)
  pso_particles   default 35     } pso_particles*(pso_iterations+1)
  pso_iterations  default 50     } evaluations
  pso_seed        default 12345  (same seed, same run, with any compiler)
  With 'pso+lm', Levenberg-Marquardt starts from up to pso_starts PSO
  points that are good and far from each other:
  pso_starts       default 5    (1: only from the best point)
  pso_ssq_factor   default 2.0  candidates: SSQ <= this times the best one,
                                and at most one point lost more than it
  pso_cluster_dist default 0.1  distance between two points: RMS of the
                                differences divided by the width of the
                                PSO box of each parameter
  The candidates are taken from best to worst; one becomes a start if it is
  farther than pso_cluster_dist from every start already chosen. The LM
  results are grouped the same way (closer than pso_cluster_dist: the same
  optimum) and listed in paraest.out, best first (fewest points lost, then
  SSQ); the final parameters and statistics are those of the best.
  PSO search box: g*, Q, eps and Tc between multiples of the initial value;
  k*, alpha, g' and g" between absolute values, narrower than the bounds
  used by Levenberg-Marquardt (k* 0.2-30, k' +-0.3, alpha +-29, g' +-2),
  widened to include the initial value; association volume and dc between
  their physical bounds:
  range_gstr      g*                    default 0.5, 1.5
  range_q         Q                     default 0.5, 2.0
  range_eps       association energy    default 0.5, 2.0
  range_tc        Tc                    default 0.9, 1.1
  range_kstr      k* (absolute values)  default 0.8, 1.2
  range_alpha     alpha (absolute)      default -10.0, 10.0
  range_gp        g' (absolute values)  default -1.0, 1.0
  range_gdd       g" (absolute values)  default -1.0, 1.0
  range_kappa     association volume    default 0.0, 20.0 (cm3/mol): bounds
                  for both PSO and Levenberg-Marquardt, not only the box
  range_kp        k' (absolute; GCA and RK-PR)  default -0.15, 0.15
  RK-PR:
  range_pc        Pc (times initial)    default 0.8, 1.25
  range_k         k (times initial)     default 0.7, 1.3
  range_delta1    delta1                default 1.0, 6.0: bounds for both
                  PSO and Levenberg-Marquardt
  lm_range_tc     Tc (times initial)    default 0.5, 2.0: Levenberg-Marquardt
  lm_range_pc     Pc (times initial)    default 0.5, 2.0  bounds (not the box)
  bubble_solver   bubble points of binary VLE data (IFL = 1, 2):
                  'tpf'    Newton-Raphson in ln K and ln P (or ln T), adapted
                           from TPfractionFlash v0.5.3 (default)
                  'gcadb'  the old GCADB routine
  PSO compares two parameter sets first by the number of points that could
  not be calculated (beyond those that already fail at the initial values),
  then by SSQ: otherwise it finds sets where most points fail and SSQ is
  small. Levenberg-Marquardt afterwards uses penaliz as usual.
Source: src/main/config.f90. Without the file the defaults are used; with
it, the values used are written to paraest.out.

Regression tests
----------------
    make test

Runs every case in tests/cases/ in tests/tmp/ and compares paraest.out,
graficos.csv and tables.csv with the case's reference/ directory (relative
tolerance 1e-6). Run them after every change: if they end with "Regression
FAILED", the change altered the results. With NUMBERS_ONLY=1 only the
numbers are compared (useful when only the wording of the output changed):

    NUMBERS_ONLY=1 tests/regression.sh ./paraest.x

Layout
------
    src/main/          main program, input/output, FUNC, scaling, statistics
    src/optimization/  optimizers (ZXSSQ: Levenberg-Marquardt)
    src/models/        thermodynamic model (GCA package) and its link with paraest
    src/equilibrium/   equilibrium calculations (flash, bubble point, isofugacity...);
                       tpf_flash.f90: flash at given V/F (bubble points)
                       gc3_flash.f90, gcsle.f90: made from GC3 and GCSLE by
                       tools/port_gc3.py and tools/port_gcsle.py
    src/models/rkpr.f90, thermopack.f90: made by tools/port_rkpr.py
    (both scripts list in the header of the generated file what they change;
    among them, bugs of the originals found with the cubics: DELTAnder used
    the whole composition arrays, VCALC screened up to V = Inf, GC3 called
    the model with negative amounts and reset indF beyond its bounds)
    (to update one of these, run its script with the new version of the
    original; do not edit the generated file)
    tests/             regression tests and reference outputs
    Archivos/          experimental data sets
    legacy/            old versions of the sources and makefiles

Versions are kept with git (git log, git tag), not in file names.
