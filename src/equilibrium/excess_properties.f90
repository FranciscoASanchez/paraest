!--------------------------------------------------------------------------------------------------------------------------
!
!  Excess properties of a binary liquid at T (K), P (atm), mole fractions
!  x(2), through THERMO (any model). Replaces GCXS (2011, GCA only), which
!  paraest used with it = 1:
!
!     ifl = 1   excess volume (cm3/mol): Z of the liquid root of the
!               mixture and of the pure components,
!               V^E = (Z_m - x1 Z_1 - x2 Z_2) R T/P
!     ifl = 2   excess enthalpy (J/mol), with the phase of minimum Gibbs
!               energy: H^E = H_m - x1 H_1 - x2 H_2 (the ideal-gas part of
!               the enthalpies of THERMO cancels out)
!
!  The pure components are taken as GCXS did: mole numbers (1, 1e-12) and
!  (1e-12, 1). Z: that of the mixture. iErr = 1 if a result is not finite.
!
subroutine excess_property(ifl, T, P, x, propEx, Z, iErr)
  use thermo_model, only: model
  implicit none
  integer, intent(in) :: ifl
  double precision, intent(in) :: T, P, x(2)
  double precision, intent(out) :: propEx, Z
  integer, intent(out) :: iErr

  integer, parameter :: NCM = 30          ! must match thermopack
  double precision, parameter :: R = 82.05D0, atm_cm3_to_J = 0.101325D0
  double precision :: prop(3), Zk(3), xn(NCM)
  integer :: k

  do k = 1, 3
    xn = 0D0
    select case (k)
    case (1)
      xn(:2) = [1D0, 1D-12]
    case (2)
      xn(:2) = [1D-12, 1D0]
    case (3)
      xn(:2) = x
    endselect
    call property(xn, prop(k), Zk(k))
  enddo
  propEx = prop(3) - x(1)*prop(1) - x(2)*prop(2)
  if (ifl == 1) then
    propEx = propEx*R*T/P
  else
    propEx = propEx*atm_cm3_to_J
  endif
  Z = Zk(3)
  iErr = 0
  if (.not. (abs(propEx) < huge(1D0)) .or. .not. (Z > 0D0)) iErr = 1

contains

  ! Z of the liquid root (ifl = 1) or enthalpy (atm cm3/mol) of the phase
  ! of minimum G (ifl = 2) of mole numbers n
  subroutine property(n, pr, Zn)
    double precision, intent(in) :: n(NCM)
    double precision, intent(out) :: pr, Zn
    double precision :: nw(NCM), lnPhi(NCM), dLPhi(NCM,NCM), dLPhiT(NCM), dLPhiP(NCM), dHn(NCM), H, Cp, B
    integer :: ic, guess
    nw = n
    Zn = 0D0
    guess = 0       ! a variable: with phase 0, ZMAX of the GCA assigns it
    if (ifl == 1) then
      call THERMO(model, 2, 1, 1, guess, T, P, nw, Zn, lnPhi, dLPhi, dLPhiT, dLPhiP, H, dHn, Cp, B, ic)
      pr = Zn
    else
      call THERMO(model, 2, 0, 2, guess, T, P, nw, Zn, lnPhi, dLPhi, dLPhiT, dLPhiP, H, dHn, Cp, B, ic)
      pr = H*sum(n(:2))
    endif
  endsubroutine property

endsubroutine excess_property
