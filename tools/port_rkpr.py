#!/usr/bin/env python3
"""Port RK-PR and thermopack from TPfractionFlash into paraest.

Usage:  python3 tools/port_rkpr.py [TPfractionFlash/src] [vRKPR] [vTPack]
        (defaults: ../TPfractionFlash/src 0.3.6 0.4.1)

Writes src/models/rkpr.f90 and src/models/thermopack.f90 (UTF-8, LF).
The routines are kept as in the originals; only the changes listed in the
headers are applied, each one checked (the script stops if a piece of text
it has to change is not found, e.g. after an update of the originals).
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / "TPfractionFlash" / "src"
vRKPR = sys.argv[2] if len(sys.argv) > 2 else "0.3.6"
vTPack = sys.argv[3] if len(sys.argv) > 3 else "0.4.1"


def load(name):
    return (src / name).read_bytes().decode("latin-1").replace("\r\n", "\n")


def replace(text, old, new, count=1):
    n = text.count(old)
    if n != count:
        sys.exit(f"port_rkpr: expected {count} occurrence(s), found {n}:\n{old}")
    return text.replace(old, new)


def routine(text, kind, name):
    """Text of one routine, from its first line to its end line (inclusive),
    preceded by the comment block right above it."""
    m = re.search(rf"^[ \t]*(?:double precision[ \t]+)?{kind}[ \t]+{name}[ \t]*\(.*?^[ \t]*end[ \t]*{kind}\b[^\n]*\n",
                  text, re.S | re.M | re.I)
    if not m:
        sys.exit(f"port_rkpr: {kind} {name} not found")
    start = m.start()
    # comment lines immediately above
    lines = text[:start].split("\n")[:-1]
    k = len(lines)
    while k > 0 and lines[k - 1].lstrip().startswith("!"):
        k -= 1
    head = "\n".join(lines[k:])
    return (head + "\n" if head else "") + m.group(0)


def write(path, header, body):
    path.write_text(header + body, encoding="utf-8")
    print(f"port_rkpr: {path.relative_to(ROOT)} ({body.count(chr(10))} lines)")


# ----------------------------------------------------------------------------
# RK-PR: whole file
# ----------------------------------------------------------------------------
rk = load(f"RKPR-v{vRKPR}.f90")
# gfortran: no variable format expressions <NC> (Intel extension).
rk = replace(rk, "18X, <NC>A10)", "18X, 30A10)", 4)
rk = replace(rk, "'|',<NC>(F8.4, 2X),'|')", "'|',30(F8.4, 2X),'|')")
# readcomp: thermoName is not declared (implicit REAL) and never used;
# gfortran rejects assigning it a string.
rk = replace(rk, '\tthermoName = "RKPR EOS"\n', "")
if "<NC>" in rk:
    sys.exit("port_rkpr: <NC> left in RKPR")

# SRK (model 2) and PR (model 3) with the RK-PR package: the same equation
# with delta1 fixed (1 and 1 + sqrt(2)) and Soave's alpha function, a(T) =
# ac [1 + k (1 - sqrt(Tr))]^2, with k = m(omega) of SRK or of PR (1976), as
# in the cubic package of the user (CEOS, routine INDAT). aTder already had
# Soave's alpha, for models < 3 (an older numbering of the models).
# readcomp takes the model from COMMON /MODEL/ (set by ReadParameters).
rk = replace(rk, "\tcommon /ENTALP/                    iEntalp\t\n",
             "\tcommon /ENTALP/                    iEntalp\t\n"
             "\tCOMMON /MODEL/                     NMODEL\t! paraest: 2 SRK, 3 PR, 4 RK-PR\n")
SRKPR_DEL1 = ("\t    if (NMODEL == 2) del1(i) = 1D0\t\t\t! paraest: SRK\n"
              "\t    if (NMODEL == 3) del1(i) = 1D0 + dsqrt(2D0)\t! paraest: PR\n")
# Input j = 0 (Tc, Pc, omega, Vc, Zrat): delta1 of the model, k = m(omega),
# and the critical volume of the model (Vc and Zrat are not used).
rk = replace(rk, "\t    del1(i) =  Dpar(1) + Dpar(2)*(Dpar(3) - Zc)**Dpar(4) + Dpar(5)*(Dpar(3) - Zc)**Dpar(6)\n",
             "\t    del1(i) =  Dpar(1) + Dpar(2)*(Dpar(3) - Zc)**Dpar(4) + Dpar(5)*(Dpar(3) - Zc)**Dpar(6)\n"
             + SRKPR_DEL1)
rk = replace(rk, "\t    rk(i) = (Apar(2)*Zc + Apar(1))*om(i)**2 + (Bpar(2)*Zc + Bpar(1))*om(i) + (Cpar(2)*Zc + Cpar(1))\n",
             "\t    rk(i) = (Apar(2)*Zc + Apar(1))*om(i)**2 + (Bpar(2)*Zc + Bpar(1))*om(i) + (Cpar(2)*Zc + Cpar(1))\n"
             "\t    if (NMODEL == 2 .OR. NMODEL == 3) then\t! paraest: SRK or PR\n"
             "\t      if (NMODEL == 2) rk(i) = 0.48D0 + om(i)*(1.574D0 - 0.176D0*om(i))\n"
             "\t      if (NMODEL == 3) rk(i) = 0.37464D0 + om(i)*(1.54226D0 - 0.26992D0*om(i))\n"
             "\t      Zc = y*OmegaB\n"
             "\t      Vceos(i) = Zc*RT/Pc(i)\n"
             "\t      Zrat = 1\n"
             "\t    endif\n")
# Input j = 1 (ac, b, delta1, k): delta1 of the model, whatever was read;
# omega from k = m(omega) (only for the output).
rk = replace(rk, "\t    READ (NIN, *) ac(i), b(i), del1(i), rk(i)\n",
             "\t    READ (NIN, *) ac(i), b(i), del1(i), rk(i)\n" + SRKPR_DEL1)
rk = replace(rk, "\t    om(i) = (-BB + dsqrt(Bb*BB - 4*AA*CC))/2/AA\n",
             "\t    om(i) = (-BB + dsqrt(Bb*BB - 4*AA*CC))/2/AA\n"
             "\t    if (NMODEL == 2) om(i) = (1.574D0 - dsqrt(max(0D0, 1.574D0**2 - 4*0.176D0*(rk(i) - 0.48D0))))/(2*0.176D0)\n"
             "\t    if (NMODEL == 3) om(i) = (1.54226D0 - dsqrt(max(0D0, 1.54226D0**2 - 4*0.26992D0*(rk(i) - 0.37464D0))))/(2*0.26992D0)\n")
rk = replace(rk, "\tIF (NMODEL < 3) THEN\n", "\tIF (NMODEL == 2 .OR. NMODEL == 3) THEN\t! paraest: SRK, PR (it was NMODEL < 3)\n")
# DELTAnder: delta1 of the mixture from the whole arrays (NCM), not the NC
# components: whatever the caller has after NC entered the mixture (critical
# points of CO2 + H2O with PR: garbage in n(3:) gave ln(phi) = NaN with
# gfortran -O2).
rk = replace(rk, "\tD1m = dot_product(rn,d1)/totn\n",
             "\tD1m = dot_product(rn(:NC), d1(:NC))/totn\t! paraest: only the NC components\n")

write(ROOT / "src/models/rkpr.f90", f"""!
!	paraest copy of RKPR-v{vRKPR}.f90 (TPfractionFlash/src), made by
!	tools/port_rkpr.py, with:
!	  - gfortran: fixed repeat counts (30) instead of <NC> (Intel extension)
!	    in the formats of the binary-parameter matrices of readcomp.
!	  - readcomp: unused assignment thermoName = "RKPR EOS" removed
!	    (undeclared, implicitly REAL; gfortran rejects it).
!	  - SRK (model 2) and PR (model 3) with this package: delta1 = 1 and
!	    1 + sqrt(2), and Soave's alpha function, a = ac [1 + k (1 - sqrt(Tr))]^2.
!	    readcomp (model from COMMON /MODEL/): delta1 of the model whatever
!	    was read; with input j = 0, k = m(omega) of SRK (0.48 + 1.574 w -
!	    0.176 w^2) or of PR 1976 (0.37464 + 1.54226 w - 0.26992 w^2) and
!	    the critical volume of the model; with j = 1, omega from k.
!	    aTder: Soave's alpha for models 2 and 3 (it was for models < 3).
!	  - DELTAnder: delta1 of the mixture from the NC components only (it
!	    used the whole arrays, including what the caller had after NC).
!
""", rk)

# ----------------------------------------------------------------------------
# thermopack: only what GCA (model 1) and RK-PR (model 4) need
# ----------------------------------------------------------------------------
tp = load(f"thermopack-v{vTPack}.f90")
keep = [("subroutine", "THERMO"), ("subroutine", "ReadParameters"),
        ("SUBROUTINE", "GCA_EoS"), ("SUBROUTINE", "RKPR_EoS"),
        ("subroutine", "Cp_GI"), ("SUBROUTINE", "TERMO"),
        ("SUBROUTINE", "ArVnder"), ("SUBROUTINE", "VCALC"),
        ("SUBROUTINE", "Bcalc"), ("subroutine", "screening"),
        ("subroutine", "deltapressure"),
        ("function", "fScld"), ("function", "fDscld")]
parts = {name: routine(tp, kind, name) for kind, name in keep}

# THERMO: models 1 and 4 only; any other model returns ic = -99.
t = parts["THERMO"]
t = re.sub(r"\n\telseif \(model == 2 \.OR\. model == 3\) then.*?(?=\n\telseif \(model == 4\) then)",
           "", t, flags=re.S)
t = re.sub(r"\n\telseif \(model == 5\) then.*?(?=\n\tendif\n)",
           "\n\telse\n\n\t  ic = -99\t! model not available in paraest\n", t, flags=re.S)
for m in ("SRKPR_EoS", "PCSAFT_EoS", "SanchezLacombe_EoS", "MTC_EoS", "gamma_phi"):
    if m in t:
        sys.exit(f"port_rkpr: {m} left in THERMO")
# SRK and PR (models 2, 3) go to RKPR_EoS too (see rkpr.f90).
t = replace(t, "\telseif (model == 4) then\n",
            "\telseif (model >= 2 .AND. model <= 4) then\t! paraest: SRK, PR, RK-PR\n")
parts["THERMO"] = t

# GCA_EoS: n_deriv and temp_deriv are initialized in their declaration
# (implicit SAVE), so after one call with calc = 5/6/9 (or 4/6/7/8/9) every
# later call computed second (or temperature) derivatives too. Reset them at
# each call, as RKPR_EoS does.
g = parts["GCA_EoS"]
g = replace(g, "\tcommon /GCA/                    NG, NGA, NST\n!\n",
            "\tcommon /GCA/                    NG, NGA, NST\n!\n\tn_deriv = 1\n\ttemp_deriv = 0\n")
parts["GCA_EoS"] = g

# ReadParameters: models 1 and 4 only. The COMMON /cubicEq/ with initialized
# variables is not valid outside BLOCK DATA (gfortran) and only served SRK/PR.
r = parts["ReadParameters"]
r = replace(r, "\tinteger                 :: iCEq = 0, NONHY = 0\n", "")
r = replace(r, "\tcommon /cubicEq/           iCEq, NONHY\n", "")
r = re.sub(r"\n\telseif \(model == 2 \.OR\. model == 3\) then.*?(?=\n\telseif \(model == 4\) then)",
           "", r, flags=re.S)
r = re.sub(r"\n\telseif \(model == 5\) then.*?(?=\n\tendif\n)",
           "\n\telse\n\n\t  write (outputFile, *) \"Model\", model, \"is not available in paraest\"\n\t  stop\n", r, flags=re.S)
# SRK and PR (models 2, 3) are read by readcomp, which takes the model from
# COMMON /MODEL/.
r = replace(r, "\tcommon /GCA/               NG, NGA, NST\n",
            "\tcommon /GCA/               NG, NGA, NST\n"
            "\tinteger                 :: common_model\n"
            "\tCOMMON /MODEL/             common_model\n")
r = replace(r, "\telseif (model == 4) then\n\n!\t  RK-PR EOS\n\t  call RKPR_version (version, thermo_name)\n",
            "\telseif (model >= 2 .AND. model <= 4) then\t! paraest: SRK, PR, RK-PR\n\n!\t  RK-PR EOS\n"
            "\t  call RKPR_version (version, thermo_name)\n"
            "\t  common_model = model\n"
            "\t  if (model == 2) thermo_name = \"SRK (RK-PR package)\"\n"
            "\t  if (model == 3) thermo_name = \"PR (RK-PR package)\"\n")
parts["ReadParameters"] = r

# ArVnder: RK-PR only (GCA does not use VCALC/TERMO).
a = parts["ArVnder"]
a = re.sub(r"\n \tELSE IF \(n_model == 5 \) THEN.*?(?=\n\tEND IF\n)", "", a, flags=re.S)
for m in ("HelmPCSAFT", "Helmhotz_SL", "Helmholtz_MTC"):
    if re.search(rf"^[^!\n]*call +{m}", a, re.M | re.I):
        sys.exit(f"port_rkpr: {m} left in ArVnder")
a = replace(a, "\tIF (n_model == 4) THEN\n", "\tIF (n_model >= 2 .AND. n_model <= 4) THEN\t! paraest: SRK, PR, RK-PR\n")
parts["ArVnder"] = a

# Bcalc: COMMON /MOL/ declared with 2 components; with more, D(i) was read
# from the wrong place. PC-SAFT and MTC branches removed.
b = parts["Bcalc"]
b = replace(b, "COMMON /MOL/     DC(2),D(2),DT(2),HA(2),HB(2)",
            "COMMON /MOL/     DC(NCM),D(NCM),DT(NCM),HA(NCM),HB(NCM)")
b = re.sub(r"\n\telseif \(n_model == 5\) then.*?(?=\n\telse\n)", "", b, flags=re.S)
for m in ("DIAMET", "MTC_covolume"):
    if re.search(rf"^[^!\n]*call +{m}", b, re.M | re.I):
        sys.exit(f"port_rkpr: {m} left in Bcalc")
parts["Bcalc"] = b

# VCALC: (1) a guess volume V0 <= B (zeta = B/V0 >= 1; e.g. the volume of
# another composition, or NaN) made ArVnder take the log of a negative number
# and, with NaN, (2) the loop never ended: every 30 iterations it screened
# again. A starting zeta outside (0, 1) is replaced by 0.5, and after 300
# iterations in all V is NaN (the caller's result is NaN: in paraest a point
# that could not be calculated).
v = parts["VCALC"]
v = replace(v, "\tIMPLICIT DOUBLE PRECISION (A-H,O-Z)\n",
            "\tuse, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan\n"
            "\tIMPLICIT DOUBLE PRECISION (A-H,O-Z)\n")
v = replace(v, "\tinteger                             :: n_deriv, NC_common, t_deriv\n",
            "\tinteger                             :: n_deriv, NC_common, t_deriv\n"
            "\tinteger                             :: iterTot\n")
v = replace(v, "\t  ZETA = B/V0\n\t  IC = ITYP\n\t  \n\tENDIF\n",
            "\t  ZETA = B/V0\n\t  IC = ITYP\n\t  \n\tENDIF\n"
            "\tIF (.NOT. (ZETA > 0D0 .AND. ZETA < 1D0)) ZETA = .5D0\t! paraest: invalid guess (V0 <= B, NaN)\n"
            "\titerTot = 0\n")
v = replace(v, "\t  V = CPV/ZETA\n\t  ITER = ITER + 1\n",
            "\t  V = CPV/ZETA\n\t  ITER = ITER + 1\n"
            "\t  iterTot = iterTot + 1\n"
            "\t  if (iterTot > 300) then\t! paraest: no convergence\n"
            "\t    V = ieee_value(V, ieee_quiet_nan)\n"
            "\t    IC = ITYP\n"
            "\t    return\n"
            "\t  endif\n")
# (3) After 30 iterations VCALC screens between CPV/zetMax and CPV/zetMin;
# zetMin is still 0 when no iterate had PCALC < P, and V = CPV/0 = Inf made
# the result NaN or not depending on the compiler (gfortran stopped with
# -ffpe-trap in CO2 + H2O with SRK). Then the bound is V = n R T/P + B
# (Z = 1 + B P/(n R T)): there n R T/(V - B) = P, and the cubics (VCALC is
# only used by them; repulsion n R T/(V - B), attraction > 0) give PCALC <= P.
# With V = n R T/P alone (Z = 1) PCALC > P when repulsion dominates (high P
# and T), and the interval would not bracket the root.
v = replace(v, "\t    call screening (20, deltapressure, CPV/zetMax, CPV/zetMin, bisecTol, V, DP)\n",
            "\t    zetLow = zetMin\n"
            "\t    if (zetLow <= 0D0) zetLow = CPV/(TOTN*RGAS*T/P + CPV)\t! paraest: no lower bound yet; V = nRT/P + B\n"
            "\t    call screening (20, deltapressure, CPV/zetMax, CPV/zetLow, bisecTol, V, DP)\n")
parts["VCALC"] = v

body = "\n!" + "-" * 90 + "\n".join([""] + [parts[n] for _, n in keep])
write(ROOT / "src/models/thermopack.f90", f"""!
!	paraest copy of thermopack-v{vTPack}.f90 (TPfractionFlash/src), made by
!	tools/port_rkpr.py. Only the routines that GCA (model 1) and RK-PR
!	(model 4; also SRK, model 2, and PR, model 3, with the RK-PR package
!	instead of the cubic package CEOS) need: THERMO, ReadParameters, GCA_EoS, RKPR_EoS, Cp_GI, TERMO,
!	ArVnder, VCALC, Bcalc, screening, deltapressure, and the external
!	functions fScld, fDscld used by screening (not paraest's module scaling,
!	whose functions are module procedures). Changes:
!	  - THERMO, ReadParameters, ArVnder, Bcalc: branches of the other models
!	    removed (THERMO returns ic = -99 for them; ReadParameters stops).
!	    Models 2 and 3 go to the RK-PR branches (RKPR_EoS, readcomp,
!	    HelmRKPR); ReadParameters puts the model in COMMON /MODEL/ for
!	    readcomp.
!	  - ReadParameters: COMMON /cubicEq/ removed (initialized variables in a
!	    COMMON outside BLOCK DATA; it only served SRK/PR).
!	  - Bcalc: COMMON /MOL/ with NCM components instead of 2.
!	  - GCA_EoS: n_deriv and temp_deriv reset at each call (initialized in
!	    the declaration, they kept the value of a previous call).
!	  - VCALC: a starting zeta = B/V0 outside (0, 1) is replaced by 0.5, and
!	    after 300 iterations it returns V = NaN (it looped forever); the
!	    screening after 30 iterations takes V = nRT/P + B as upper bound of V
!	    when it has none yet (zetMin = 0 gave V = Inf; there PCALC <= P).
!
""", body)
