
MODULE DG

   USE mod_sizes, only: mne, mnp, mneta, mnbfr, mnei, mnffr, mnbfr

   implicit none
   private
   public :: ze, ze_nodal, U_modal, V_modal, nedel, wdflg, neled, ncele, dg_basis
   public :: rhs_ze, g2root, slopeflag
   public :: phi_corner, el_count, eletab, leq, nleq, nleqg
   public :: needn, qnph_dg, qnam_dg, nedno
   public :: sinnx, cosnx, hb, xlen, nedsd, niedn, nagp, xfac, yfac
   public :: dbathdx, bath, srfac, sfac_elem, phi_area, negp, phi_edge
   public :: wegp, bathed, sfaced, xegp, emo_dg, efa_dg
   public :: M_inv, dbathdy, needs, nieds, dofh, pa
   public :: mned, nedges
   public :: psi2, psi3, psi1, etiminc_dg
   public :: edgeq, nfeds, qtratio
   public :: nfedn, fluxtype, jumpX, jumpY
   public :: trace_node

   ! Local number of the node whose momentum terms are printed this step
   ! (0 = none). Set each step by DG_HYDRO_TIMESTEP from the &dgControl
   ! traceNode/traceStart options (dg_control module).
   integer :: trace_node = 0

   protected :: nedel, neled
   protected :: g2root, slopeflag
   protected :: phi_corner, el_count, eletab, leq, nleq, nleqg
   protected :: needn, nedno
   protected :: sinnx, cosnx, hb, xlen, nedsd, niedn, nagp, xfac, yfac
   protected :: dbathdx, bath, srfac, sfac_elem, phi_area, negp, phi_edge
   protected :: wegp, bathed, sfaced, xegp, emo_dg, efa_dg
   protected :: M_inv, dbathdy, needs, nieds, dofh, pa
   protected :: psi2, psi3, psi1, etiminc_dg
   protected :: edgeq, nfeds, qtratio
   protected :: nfedn

   public :: prep_DG, modal_to_nodal

   integer, parameter, private :: sz = 8

  !! Listing of public variables

   REAL(SZ), ALLOCATABLE :: ZE(:, :, :)
  !! `ze(i,j,k)` = ith mode of water elevation on element j at RK stage k
   REAL(SZ), ALLOCATABLE :: ZE_nodal(:, :, :)
   !! nodal representation of ZE, local to each element. Contains two timesteps.
   REAL(SZ), ALLOCATABLE :: U_modal(:, :)
  !! `u_modal(i,j)` = ith mode of x-velocity on element j
   real(sz), ALLOCATABLE :: V_modal(:, :)
  !! `v_modal(i,j)` = ith mode of y-velocity on element j
   INTEGER, ALLOCATABLE :: WDFLG(:)
  !! Same as `NOFF(j)`: 1 if element j is wet, 0 if dry
   INTEGER, ALLOCATABLE :: NCELE(:)
  !! `NCELE` = `NOFF*NODECODE(n1)*NODECODE(n2)*NODECODE(n3)`
   real(sz), ALLOCATABLE :: jumpX(:), jumpY(:)

   integer :: fluxtype
   integer :: dofh
  !! DG polynomial order (degrees of freedom). Currently only 1 is supported.

   integer :: NAGP(8)
  !! `NAGP(i)` = number of area quadrature points for dofh = i
   integer :: NEGP(8)
  !! `NEGP(i)` = number of edge quadrature points for dofh = i

   INTEGER :: EL
   INTEGER :: J1, J2, J3 
   INTEGER :: NCHECK(8), NEDGES
   INTEGER, PARAMETER :: NRK = 1
  !! Number of time-stepping stages: forward Euler, eq. (5)
   INTEGER :: NIEDS, NLEDS, NEEDS, NFEDS, NREDS, NEBEDS, NIBEDS
   INTEGER :: NIBSEG, NEBSEG
   INTEGER :: MNED
   INTEGER, TARGET :: MODAL_IC
   INTEGER, TARGET :: SLOPEFLAG
   Integer, TARGET :: pl, ph
   INTEGER :: pa
   !

   !.....Declare real variables

   REAL(SZ) :: DOT, DPHIDX, DPHIDY
   REAL(SZ) :: EL_ANG
   REAL(SZ) :: MAG1, MAG2
   REAL(SZ) :: S1, S2, SAV

   !     sb...Wetting and drying

   ! LEDGE_NVEC(1,1:3,1:NELEM) = whether a node is on the land boundary
   ! LEDGE_NVEC(2,1:3,1:NELEM) = x component of the normal vector
   ! LEDGE_NVEC(3,1:3,1:NELEM) = y component of the normal vector

   !Declare some stuff for function parsing for bed load


   !.....Declare real variable arrays

   REAL(SZ) :: DRPSI(3), DSPSI(3)
   REAL(SZ) :: VEC1(2), VEC2(2)

   !.....Declare allocatable integer arrays

   INTEGER, ALLOCATABLE :: NCOUNT(:)
   INTEGER, ALLOCATABLE :: NEDEL(:, :), NEDNO(:, :), NEDSD(:, :)
   INTEGER, ALLOCATABLE :: NIEDN(:), NLEDN(:), NEEDN(:)
   INTEGER, ALLOCATABLE :: NFEDN(:), NREDN(:), NEBEDN(:), NIBEDN(:)
   INTEGER, ALLOCATABLE :: NIBSEGN(:, :)
   INTEGER, ALLOCATABLE :: NEBSEGN(:)
   INTEGER, ALLOCATABLE :: EL_NBORS(:, :)
   INTEGER, ALLOCATABLE :: BACKNODES(:, :)

   !.....Declare allocatable real arrays

   REAL(SZ), ALLOCATABLE :: BATH(:, :, :), DBATHDX(:, :, :), DBATHDY(:, :, :)
   REAL(SZ), ALLOCATABLE :: SFAC_ELEM(:, :, :)
   REAL(SZ), ALLOCATABLE :: BATHED(:, :, :, :), SFACED(:, :, :, :)
   REAL(SZ), ALLOCATABLE :: COSNX(:), SINNX(:)
   REAL(SZ), ALLOCATABLE :: DP_NODE(:, :, :)
   REAL(SZ), ALLOCATABLE :: DP_VOL(:, :)
   REAL(SZ), ALLOCATABLE :: DRPHI(:, :, :), DSPHI(:, :, :)
   REAL(SZ), ALLOCATABLE :: DRDX(:), DSDX(:), DRDY(:), DSDY(:)
   REAL(SZ), ALLOCATABLE :: EFA_DG(:, :, :), EMO_DG(:, :, :)
   REAL(SZ), ALLOCATABLE :: UFA_DG(:, :, :), UMO_DG(:, :, :)
   REAL(SZ), ALLOCATABLE :: VFA_DG(:, :, :), VMO_DG(:, :, :)
   REAL(SZ), ALLOCATABLE :: XLEN(:)
   REAL(SZ), ALLOCATABLE :: HB(:, :, :)
   REAL(SZ), ALLOCATABLE :: MANN(:, :)
   REAL(SZ), ALLOCATABLE :: M_INV(:, :)
   REAL(SZ), ALLOCATABLE :: PHI_AREA(:, :, :), PHI_EDGE(:, :, :, :)
   REAL(SZ), ALLOCATABLE :: PHI_CORNER(:, :, :)
   REAL(SZ), ALLOCATABLE :: PHI_CHECK(:, :, :)
   REAL(SZ), ALLOCATABLE :: PHI_INTEGRATED(:, :)
   REAL(SZ), ALLOCATABLE :: PSI1(:, :), PSI2(:, :), PSI3(:, :)
   REAL(SZ), ALLOCATABLE :: CORI_EL(:), FRIC_EL(:)
   REAL(SZ), ALLOCATABLE :: DPE_MIN(:)
   REAL(SZ), ALLOCATABLE :: QNAM_DG(:, :, :), QNPH_DG(:, :, :)
   REAL(SZ), ALLOCATABLE :: RHS_ZE(:, :, :)
   REAL(SZ), ALLOCATABLE :: XAGP(:, :), YAGP(:, :), WAGP(:, :)
   REAL(SZ), ALLOCATABLE :: XEGP(:, :),  WEGP(:, :)
   REAL(SZ), ALLOCATABLE :: SL3(:, :)
   REAL(SZ), ALLOCATABLE :: XBC(:), YBC(:)
   REAL(SZ), ALLOCATABLE :: XFAC(:, :, :, :), YFAC(:, :, :, :), &
                            SRFAC(:, :, :, :)
   REAL(SZ), ALLOCATABLE :: EDGEQ(:, :, :, :)
   REAL(SZ), ALLOCATABLE :: PHI(:)

   !.....These (below) are defined in prep_slopelim.F

   Integer, Allocatable :: bj(:)
   Real(SZ), Allocatable :: f(:, :, :, :)

   !.....These (below) are defined in slopelimiter.F


   ! namo - for ADCIRC -----------------------------------------------


   real(sz) :: G2ROOT

   REAL(SZ) :: etiminc_dg



   ! initialized in prep_DG.F
   REAL(SZ), ALLOCATABLE ::    UMO(:, :), UFA(:, :), VMO(:, :), VFA(:, :)

   ! initialized in prep_DG.F
   INTEGER, ALLOCATABLE :: EL_COUNT(:)


   ! initialized in hstart.F

   ! initialized in write_results.F (temp variable?)

   ! init in prep_DG.F
   real(sz) :: qtratio

   ! initialized in prep_DG.F
   INTEGER, ALLOCATABLE :: NNOEL(:, :)

   ! initialized in read_input.F
   ! same as ibtype_orig in ADCIRC
   !INTEGER,ALLOCATABLE ::    SEGTYPE(:)

   ! initialized in prep_DG.F
   REAL(SZ), ALLOCATABLE :: ANGTAB(:, :)
   integer, allocatable :: ELETAB(:, :)
   !INTEGER,ALLOCATABLE ::    NEITAB(:,:), neigh_elem(:,:)

   ! initialized in read_input.F
   ! this is probably the same as ndel?
   !integer, allocatable :: NEIGH_ELEM(:,:)

   ! init in prep_DG.F

   ! init in prep_DG.F
   real(sz), allocatable :: ydub(:, :, :)

   ! init in prep_DG.F
   real(8) :: x1, x2, x3, y1, y2, y3

   ! init in read_input.F / prep_DG.F
   integer :: nstartdry

   ! init in create_edge_data.F
   INTEGER, ALLOCATABLE ::    EDFLG(:, :)

   ! init in create_edge_data.F
   INTEGER, ALLOCATABLE ::    NELED(:, :)

   ! init in read_input.F
   ! NOTE: nndel = nneighele and ndel = neitabele
   !$$$      integer, allocatable :: nndel(:) ! number of elements associated with a node
   !$$$      integer, allocatable :: ndel(:,:) ! NDEL(I,J) = number of Jth element associated with node I
   !$$$      integer MNNDEL            ! max number of elements associated with a node

   ! init in create_edge_data.F
   INTEGER, ALLOCATABLE ::    NOT_AN_EDGE(:), weir_buddy_node(:, :)
   INTEGER, ALLOCATABLE ::    ONE_OR_TWO(:)

   ! more variables not in prep_DG but somewhere else in dgswem
   ! init in adcirc.F
   REAL(SZ) :: NLEQ, LEQ, NLEQG


   !**********************END OF DATA DECLARATIONS ***********************

CONTAINS

   !namo - allocate DG variables not in ADCIRC global.F

   subroutine alloc_adcirc()
      ALLOCATE (UMO(MNBFR, MNETA), UFA(MNBFR, MNETA))
      ALLOCATE (VMO(MNBFR, MNETA), VFA(MNBFR, MNETA))
      !ALLOCATE ( EL_COUNT(MNP) )
      !ALLOCATE ( NNOEL(MNP,mnei),CENTAB(MNP,mnei+1) )
      !ALLOCATE (ELETAB(MNP,mnei+1),ANGTAB(MNP,mnei+1))
      ALLOCATE (YDUB(36, MNE, 8))
      ALLOCATE (EDFLG(3, MNE))
      ALLOCATE (NELED(3, MNE))
      ALLOCATE (NOT_AN_EDGE(MNP))
      ALLOCATE (WEIR_BUDDY_NODE(MNP, 2))
      allocate (one_or_two(mnp))
      allocate (jumpX(MNP), jumpY(MNP))

   end subroutine alloc_adcirc

   subroutine ALLOC_NNOEL1()
      allocate (el_count(mnp))
   end subroutine ALLOC_NNOEL1

   SUBROUTINE ALLOC_NNOEL2(maxel)
     integer, intent(in) :: maxel
      ALLOCATE (NNOEL(MNP, MAXEL))
      ALLOCATE (ELETAB(MNP, MAXEL + 1), ANGTAB(MNP, MAXEL + 1))
   end subroutine ALLOC_NNOEL2

   !.....Set edge array sizes


   SUBROUTINE ALLOC_EDGES1()
      ALLOCATE (NEDNO(2, MNED), NEDEL(2, MNED), NEDSD(2, MNED))
      ALLOCATE (NIBSEGN(2, MNED))
      ALLOCATE (NEBSEGN(MNED))
      ALLOCATE (NIEDN(MNED), NLEDN(MNED), NEEDN(MNED))
      ALLOCATE (NFEDN(MNED), NREDN(MNED), NIBEDN(MNED), NEBEDN(MNED))
      ALLOCATE (NCOUNT(MNED))
      ALLOCATE (COSNX(MNED), SINNX(MNED), XLEN(MNED))
      RETURN
   end subroutine ALLOC_EDGES1

   !.....Set DG SWE array sizes

   SUBROUTINE ALLOC_DG1()
      ALLOCATE (EFA_DG(MNBFR, NEEDS + 2, 2), EMO_DG(MNBFR, NEEDS + 2, 2))
      ALLOCATE (UFA_DG(MNBFR, NEEDS + 2, 2), UMO_DG(MNBFR, NEEDS + 2, 2))
      ALLOCATE (VFA_DG(MNBFR, NEEDS + 2, 2), VMO_DG(MNBFR, NEEDS + 2, 2))
      RETURN
   end subroutine ALLOC_DG1

   SUBROUTINE ALLOC_DG2()
      ALLOCATE (QNAM_DG(MNFFR, NFEDS, 2), QNPH_DG(MNFFR, NFEDS, 2))
      RETURN
   end subroutine ALLOC_DG2

   SUBROUTINE ALLOC_DG3()
      RETURN
   end subroutine ALLOC_DG3

   SUBROUTINE ALLOC_DG4()
      !sb-20070228 NRK+1-->NRK+2 --- XX(:,:,NRK+2) will be used by slope limiter
      ALLOCATE (HB(DOFH, MNE, NRK + 2))
      ALLOCATE (MANN(DOFH, MNE)) !,arrayfix(DOFH,MNE,NRK+2) )
      ALLOCATE (U_modal(DOFH, MNE), V_modal(DOFH, MNE))
      ALLOCATE (ZE(DOFH, MNE, NRK + 2))
      ALLOCATE (ZE_nodal(3, MNE, 2))
      !sb-20060711 For wet/dry
      ALLOCATE (DPE_MIN(MNE))
      !em-2012 for sediment

      !--
      !sb-20070101
      !--
      ALLOCATE (RHS_ZE(DOFH, MNE, NRK))
      ALLOCATE (DRDX(MNE), DSDX(MNE), DRDY(MNE), DSDY(MNE))
      ALLOCATE (CORI_EL(MNE), FRIC_EL(MNE))
      ALLOCATE (PHI(DOFH))
      RETURN
   end subroutine ALLOC_DG4

   !.....Set sizes for arrays used in orthobasis


   !.....Set sizes for arrays for area integrals

   SUBROUTINE ALLOC_AREA_GAUSS()
      ALLOCATE (XAGP(NAGP(ph), ph), YAGP(NAGP(ph), ph), WAGP(NAGP(ph), ph))
      ALLOCATE (PHI_AREA(DOFH, NAGP(ph) + 1, ph))
      ALLOCATE (DSPHI(DOFH, NAGP(ph) + 1, ph), DRPHI(DOFH, NAGP(ph) + 1, ph))
      ALLOCATE (PHI_CORNER(DOFH, 3, ph))
      ALLOCATE (PSI1(NAGP(ph), ph), PSI2(NAGP(ph), ph), PSI3(NAGP(ph), ph))
      ALLOCATE (BATH(NAGP(ph), MNE, ph), DBATHDX(NAGP(ph), MNE, ph))
      Allocate (DBATHDY(NAGP(ph), MNE, ph))
      ALLOCATE (SFAC_ELEM(NAGP(ph), MNE, ph))
      ALLOCATE (XFAC(DOFH, NAGP(ph), MNE, ph), YFAC(DOFH, NAGP(ph), MNE, ph))
      ALLOCATE (SRFAC(DOFH, NAGP(ph), MNE, ph))
      RETURN
   end subroutine ALLOC_AREA_GAUSS

   !.....Set sizes for arrays for edge integrals

   SUBROUTINE ALLOC_EDGE_GAUSS()
      ALLOCATE (XEGP(NEGP(ph), ph), WEGP(NEGP(ph), ph))
      ALLOCATE (PHI_EDGE(DOFH, NEGP(ph) + 1, 3, ph))
      ALLOCATE (M_INV(DOFH, ph))
      ALLOCATE (BATHED(NEGP(ph), 3, MNE, ph), SFACED(NEGP(ph), 3, MNE, ph))
      ALLOCATE (EDGEQ(DOFH, NEGP(ph), 3, ph))
      RETURN
   end subroutine ALLOC_EDGE_GAUSS

   !.....Set sizes for the arrays for the slope limiter
   !.....slopelim arrays

   SUBROUTINE ALLOC_SLOPELIM()
      ALLOCATE (XBC(MNE), YBC(MNE))
      ALLOCATE (EL_NBORS(4, MNE))
      ALLOCATE (SL3(3, MNE))

      !.....These are defined in prep_slopelim.F

      ALLOCATE (bj(dofh))
      ALLOCATE (f(MNE, NAGP(ph), 0:ph, 0:ph))

      !.....These (below) are defined in slopelimiter.F (slopelimiter4)


   end subroutine ALLOC_SLOPELIM

   !sb...Set sizes for arrays for wetting and drying
   SUBROUTINE ALLOC_DG_WETDRY()
      ALLOCATE (WDFLG(MNE), ncele(MNE))
      ALLOCATE (DP_VOL(MNE, ph))
      ALLOCATE (PHI_INTEGRATED(DOFH, ph))
      ALLOCATE (PHI_CHECK(DOFH, NCHECK(ph), ph))
      ALLOCATE (DP_NODE(NCHECK(ph), MNE, ph))
      RETURN
   end subroutine ALLOC_DG_WETDRY


   SUBROUTINE PREP_DG()
    !! Allocate and initialize DG variables for solving the
    !! continuity equation

      use adc_constants, only: G, rad2deg
      use mod_terminate, only: terminate, ADCIRC_EXIT_FAILURE
      use mod_sizes, only: myproc, mnffr
      USE GLOBAL, only: ftiminc, eta2, efa, emo, noff, h2, &
                        qnin1, qnam, qnph, qnin2, qtime1, h0, ifwind, nbfr, nffr, &
                        corif, &
                        IM, nolica, nolicat, nolifa, ihot, statim
      USE NodalAttributes, ONLY: STARTDRY, FRIC, GeoidOffset, &
                                 LoadGeoidOffset, LoadManningsN, ManningsN
#ifdef CMPI
      use MESSENGER_ELEM, only: msg_table_elem, message_start_elem
#endif
      use BOUNDARIES, only: NOPE, NVDLL, nvell, nbou, nvel, ibtype_orig, lbcodei
      use mesh, only: NE, NM, neitab, nneigh, ics,  sfea0,  &
                     X, Y, areas, DP, SFAC

      IMPLICIT NONE

      ! dummy
      integer :: maxel

      !.....Declare local variables
      logical :: wetflag
      real(sz) :: col
      real(sz) :: qtratio_dg, ze_dg

      integer :: n1, n2, n3
      INTEGER :: II, l, DOF_0, j, k, kk, jj, i, chi,  Q, M, P, SZ2, w, III
      real(sz) :: ireal, jreal, kreal, jjreal
      REAL(SZ) :: AREA,  DP_MIN, XP, YP, timedg
      REAL(SZ) :: ZE1, ZE2, ZE3
      REAL(SZ), Allocatable :: VERT(:, :), BASIS(:), DBASIS(:, :)
      REAL(SZ), Allocatable :: PTS(:, :), WTS(:), PT(:)
      real(sz) :: R
      integer :: ELEM, ADDGP, NEDGS
      integer :: phh, DIM, NQEDS
      Real(SZ), allocatable :: hbo(:, :, :), &
                               ydubo(:, :)
      Real(SZ), allocatable :: YELEM(:), YED(:), HB1(:, :, :, :), zeo(:, :, :)

      !     ....................................................................

      !.....Allocate variables from DG not already in ADCIRC
      call alloc_adcirc()

      !.....Define variables from read fort.dg routine (will be added later)
      TIMEDG = statim
      DIM = 2
      PL = 1
      PH = 1
      SLOPEFLAG = 6
      fluxtype = 2
      G2ROOT = SQRT(G/2.d0)

      !.....Set nonlinear flags
      ! Linear vs. nonlinear DG continuity follows NOLIFA, the ADCIRC finite-amplitude
      ! flag: NOLIFA=0 uses the still-water depth HB in the flux and wave speed
      ! (linear), NOLIFA>=1 uses HB+ZE. (DG-SWEM keyed this on NOLICAT, which in
      ! ADCIRC only refers to a GWCE time-derivative advective term.)
      if (nolifa == 0) then
         NLEQ = 0
         LEQ = 1
      else
         NLEQ = 1
         LEQ = 0
      end if
      NLEQG = NLEQ*G

      ! The linear LLF wave speed sqrt(g*HB) is NaN wherever HB <= 0.
      if (nolifa == 0 .and. minval(DP) <= 0.d0) then
         call terminate(exit_code=ADCIRC_EXIT_FAILURE, message= &
            'NOLIFA=0 makes the DG continuity equation linear (depth = still-water '// &
            'depth), which needs DP > 0 everywhere, but this mesh has DP <= 0. '// &
            'Use NOLIFA=2 for wetting and drying.')
      end if

      IFWIND = 1
      Allocate ( hbo(36, MNE, 1), &
                ydubo(36, mne))
      Allocate (YELEM(ph), YED(ph), zeo(36, mne, 1))
      Allocate (PT(DIM))

      R = 6378206.4d0


      !.....Compute the degrees of freedom per element

      DOF_0 = (pl + 1)*(pl + 2)/2
      dofh = (ph + 1)*(ph + 2)/2

      pa = pl


      !.....Compute the number of gauss points needed for the edge integrals

      CALL ALLOC_DG4()
      pa = pl

      do chi = pl, ph
         NEGP(chi) = chi + 1
      end do

#ifdef CMPI
      CALL MSG_TABLE_ELEM() ! Read Message-Passing Tables
#endif

      !.....Create the edge based data

      IF (MYPROC == 0) THEN
         PRINT *, 'CREATING EDGE DATA...'
         PRINT *, ''
      END IF
      CALL CREATE_EDGE_DATA()
      IF (MYPROC == 0) THEN
         print *, 'CREATING EDGE DATA DONE'
         print *, ''
      END IF

#ifdef CMPI
      CALL MESSAGE_START_ELEM() ! Startup persistent message passing
#endif

      !.....Re-arrange elevation specified boundary segment data for DG

      IF (NEEDS > 0) THEN
         CALL ALLOC_DG1()
         II = 1
         JJ = 1
         DO I = 1, NBFR
            DO J = 1, NOPE
               DO K = 1, NVDLL(J) - 1
                  EMO_DG(I, II, 1) = EMO(I, JJ)
                  EMO_DG(I, II, 2) = EMO(I, JJ + 1)
                  EFA_DG(I, II, 1) = EFA(I, JJ)
                  EFA_DG(I, II, 2) = EFA(I, JJ + 1)
                  UMO_DG(I, II, 1) = UMO(I, JJ)
                  UMO_DG(I, II, 2) = UMO(I, JJ + 1)
                  UFA_DG(I, II, 1) = UFA(I, JJ)
                  UFA_DG(I, II, 2) = UFA(I, JJ + 1)
                  VMO_DG(I, II, 1) = VMO(I, JJ)
                  VMO_DG(I, II, 2) = VMO(I, JJ + 1)
                  VFA_DG(I, II, 1) = VFA(I, JJ)
                  VFA_DG(I, II, 2) = VFA(I, JJ + 1)
                  II = II + 1
                  JJ = JJ + 1
               END DO
               JJ = JJ + 1
            END DO
            II = 1
            JJ = 1
         END DO
      END IF

      !.....Re-arrange non-zero flow specified boundary segment data for DG

      IF (NFEDS > 0) THEN
         CALL ALLOC_DG2()
         II = 1
         JJ = 1
         DO I = 1, MNFFR
            IF (NFFR == 0) THEN
               QTRATIO_DG = (TIMEDG - QTIME1)/FTIMINC
               NQEDS = 0
               DO J = 1, NVEL
                  IF ((LBCODEI(J) == 2) .OR. (LBCODEI(J) == 12) &
                      .OR. (LBCODEI(J) == 22)) THEN
                     NQEDS = NQEDS + 1
                     IF (NQEDS <= NFEDS) THEN
                        QNAM_DG(1, NQEDS, 1) = (QNIN1(J) + &
                                                QTRATIO_DG*(QNIN2(J) - QNIN1(J)))
                        QNPH_DG(1, NQEDS, 1) = 0.D0
                        QNAM_DG(1, NQEDS, 2) = (QNIN1(J + 1) + &
                                                QTRATIO_DG*(QNIN2(J + 1) - QNIN1(J + 1)))
                        QNPH_DG(1, NQEDS, 2) = 0.D0
                     END IF
                  END IF
               END DO
            ELSE
               DO J = 1, NBOU
                  IF ((ibtype_orig(J) == 2) .OR. (ibtype_orig(J) == 12) &
                      .OR. (ibtype_orig(J) == 22)) THEN
                     DO K = 1, NVELL(J) - 1
                        QNAM_DG(I, II, 1) = QNAM(I, JJ)
                        QNAM_DG(I, II, 2) = QNAM(I, JJ + 1)
                        QNPH_DG(I, II, 1) = QNPH(I, JJ)
                        QNPH_DG(I, II, 2) = QNPH(I, JJ + 1)
                        II = II + 1
                        JJ = JJ + 1
                     END DO
                     JJ = JJ + 1
                  END IF
               END DO
               II = 1
               JJ = 1
            END IF
         END DO
      END IF

      !.....If there are internal barriers allocate some stuff

      IF (NIBEDS /= 0) CALL ALLOC_DG3()

      !.....Allocate the array for node to element table

      CALL ALLOC_NNOEL1()

      !.....Determine the number of elements connected at each node

      EL_COUNT = 0
      MAXEL = 1
      DO K = 1, 3
         DO J = 1, MNE
            N1 = NM(J, K)
            EL_COUNT(N1) = EL_COUNT(N1) + 1
         END DO
      END DO
      MAXEL = MAXVAL(EL_COUNT)

      !.....Allocate the array for the node to element table

      CALL ALLOC_NNOEL2(maxel)

      !.....Construct node to element table

      EL_COUNT = 0
      DO K = 1, 3
         DO J = 1, MNE
            N1 = NM(J, K)
            NNOEL(N1, 1 + EL_COUNT(N1)) = J
            EL_COUNT(N1) = EL_COUNT(N1) + 1
         END DO
      END DO

      !.....Construct node to element angle table

      DO I = 1, MNP
         !ETAMAX(I) = -99999
         KK = 1
         ELETAB(I, 1) = I
         S1 = SFAC(I)
         J1 = NEITAB(I, 1)
         DO K = 1, NNEIGH(I) - 1
            J2 = NEITAB(I, 1 + K)
            IF (K < (NNEIGH(I) - 1)) THEN
               J3 = NEITAB(I, 2 + K)
            ELSE
               J3 = NEITAB(I, 2)
            END IF
            DO J = 1, EL_COUNT(I)
               EL = NNOEL(I, J)
               N1 = NM(EL, 1)
               N2 = NM(EL, 2)
               N3 = NM(EL, 3)
               IF ((J1 == N1) .OR. (J1 == N2) .OR. (J1 == N3)) THEN
                  IF ((J2 == N1) .OR. (J2 == N2) .OR. (J2 == N3)) THEN
                     IF ((J3 == N1) .OR. (J3 == N2) .OR. (J3 == N3)) THEN
                        ELETAB(I, 1 + KK) = EL
                        S2 = SFAC(J2)
                        SAV = (S1 + S2)/2.D0
                        VEC1(1) = X(J1) - X(J2)
                        VEC1(2) = SAV*(Y(J1) - Y(J2))
                        VEC2(1) = X(J1) - X(J3)
                        VEC2(2) = SAV*(Y(J1) - Y(J3))
                        MAG1 = SQRT(VEC1(1)**2 + VEC1(2)**2)
                        MAG2 = SQRT(VEC2(1)**2 + VEC2(2)**2)
                        DOT = DOT_PRODUCT(VEC1, VEC2)
                        EL_ANG = ACOS(DOT/(MAG1*MAG2))
                        ANGTAB(I, KK + 1) = RAD2DEG*EL_ANG
                        KK = KK + 1
                        exit
                     END IF
                  END IF
               END IF
            END DO
         END DO
      END DO

      !     C.....Allocate some DG stuff

      !     CALL ALLOC_DG4()

      !.....Initialize the DG arrays

      ZE = 0.D0
      zeo = 0.D0
      hbo = 0.D0
      hb = 0.D0
      RHS_ZE = 0.D0
      !.....If using modal initial conditions transform the bathymetry from
      !.....nodal coordinates to modal dof

      ! namo - set eta to constant to test projection to modal
      ! ETA2 = 0.1
      ! hotstart = .false.

      DO J = 1, MNE
         N1 = NM(J, 1)
         N2 = NM(J, 2)
         N3 = NM(J, 3)
         hbo(1, J, 1) = 1.D0/3.D0*(DP(N1) + DP(N2) + DP(N3))
         hbo(2, J, 1) = -1.D0/6.D0*(DP(N1) + DP(N2)) + 1.D0/3.D0*DP(N3)
         hbo(3, J, 1) = -0.5D0*DP(N1) + 0.5D0*DP(N2)

         ydubo(1, J) = 1.D0/3.D0*(Y(N1) + Y(N2) + Y(N3))
         ydubo(2, J) = -1.D0/6.D0*(Y(N1) + Y(N2)) &
                       + 1.D0/3.D0*Y(N3)
         ydubo(3, J) = -0.5D0*Y(N1) + 0.5D0*Y(N2)

         ! namo - if hotstart from adcirc

         if (IHOT /= 0) then

            ZE(1, J, 1) = 1.D0/3.D0*(ETA2(N1) + ETA2(N2) + ETA2(N3))
            ZE(2, J, 1) = -1.D0/6.D0*(ETA2(N1) + ETA2(N2)) + 1.D0/3.D0*ETA2(N3)
            ZE(3, J, 1) = -0.5D0*ETA2(N1) + 0.5D0*ETA2(N2)

            do I = 1, 3
               col = ze(i, j, 1) + hbo(i, j, 1)
            end do
         end if
      END DO

      if (LoadManningsN) then
         DO J = 1, NE
            N1 = NM(J, 1)
            N2 = NM(J, 2)
            N3 = NM(J, 3)
            MANN(1, J) = 1.D0/3.D0*(ManningsN(N1) &
                                    + ManningsN(N2) + ManningsN(N3))
            MANN(2, J) = -1.D0/6.D0*(ManningsN(N1) &
                                     + ManningsN(N2)) + 1.D0/3.D0*ManningsN(N3)
            MANN(3, J) = -0.5D0*ManningsN(N1) + 0.5D0*ManningsN(N2)
         END DO
      end if

      IF (MODAL_IC == 0) THEN
         !     this assumes a cold start
         if (LoadGeoidOffset) then
            DO J = 1, NE
               N1 = NM(J, 1)
               N2 = NM(J, 2)
               N3 = NM(J, 3)
               zeo(1, J, 1) = 1.d0/3.d0*(GeoidOffset(N1) + GeoidOffset(N2) + &
                                         GeoidOffset(N3))
               zeo(2, J, 1) = -1.d0/6.d0*(GeoidOffset(N1) + GeoidOffset(N2)) &
                              + 1.d0/3.d0*GeoidOffset(N3)
               zeo(3, J, 1) = -.5d0*GeoidOffset(N1) + .5d0*GeoidOffset(N2)
            END DO
         end if
      END IF

      !--

      !As part of initializing the system, let us determine the partials
      !of the sediment discharge equation, fed in by fort.dg


      IF (MYPROC == 0) THEN
         print *, 'PREP FOR WET/DRY BEGINS...'
      END IF

      !.....1. Set initial surface elevation above the bed elevation
      !.....if wetting-and-drying is enabled and the initial water depth is
      !.....not specified by fort.12
      !.....2. Set wet-and-dry elemental flags
      !.....3. Set the DOF at dry elements = 1
      do j = 1, ph
         jj = 2*j
         NEGP(j) = CEILING(real((jj + 3),8)/2.0d0)
      end do

      NCHECK(1) = 3

      CALL ALLOC_DG_WETDRY()
      PHI_CHECK = 0.D0

      !.....Retrieve the normals to the edges

      CALL CALC_NORMAL()
      !***********************************************************************
      !.....Master element: triangle (ELEM = 1). Only linear triangles (ph = 1)
      !.....are supported.
      ELEM = 1

      !.....Area integral quadrature: 3-point rule exact for degree 2*ph = 2

      phh = 2*ph
      NAGP(ph) = 3
      call ALLOC_AREA_GAUSS()
      do j = 1, ph
         SZ2 = NAGP(j)
         Allocate (PTS(SZ2, DIM), WTS(SZ2))

         call QUADRATURE(2*j, 'TRIANGLE', PTS, WTS, NAGP(j), SZ2, 2)
         XAGP(1:NAGP(j), j) = PTS(1:NAGP(j), 1)
         YAGP(1:NAGP(j), j) = PTS(1:NAGP(j), 2)

         WAGP(1:NAGP(j), j) = WTS(1:NAGP(j))
         Deallocate (PTS, WTS)
      end do
      !.....Retrieve the edge integral gauss quadrature points

      do j = 1, ph

         if (j == 1) then

            NEGP(ph) = CEILING(real((phh + 3),8)/2.0d0)
            CALL ALLOC_EDGE_GAUSS()

         end if
         jj = 2*j
         SZ2 = CEILING(real((jj + 3),8)/2.0d0)
         NEGP(j) = SZ2

         Allocate (PTS(SZ2, 1), WTS(SZ2))
         CALL gauss_lobatto_legendre(NEGP(j), PTS, WTS)

         XEGP(1:NEGP(j), j) = PTS(1:NEGP(j), 1)
         WEGP(1:NEGP(j), j) = WTS(1:NEGP(j))
         Deallocate (PTS, WTS)
      end do

      !.....Evaluate the orthogonal basis and its derivatives at the area
      !.....gauss quadrature points

      !.....Determine vertices and element barycenter by elements type

      Allocate (VERT(3, DIM))
      VERT(1, :) = [-1.D0, -1.D0]
      VERT(2, :) = [1.D0, -1.D0]
      VERT(3, :) = [-1.D0, 1.D0]
      ADDGP = 3

      !.....Loop over orders of polynomials required
      do w = 1, ph
         P = w
         L = w
         SZ2 = (P + 2)*(P + 1)**(DIM - 1)/2
         Allocate (BASIS(SZ2), DBASIS(SZ2, DIM))

         !.......Calculate orthogonal basis functions and derivatives at
         !.......gauss area integral points, element barycenter and vertices

         !....Loop over area gauss points, then vertices
         do Q = 1, NAGP(L) + ADDGP
            if (Q <= NAGP(L)) then
               PT(1) = XAGP(Q, L)
               PT(2) = YAGP(Q, L)
            else
               PT(1) = VERT(Q - NAGP(L), 1)
               PT(2) = VERT(Q - NAGP(L), 2)
            end if

            !...........Evaluate basis functions for specified element at current
            !...........point, order basis functions hierarchically
            call ORTHOGONAL_BASIS(ELEM, PT, P, DIM, BASIS, DBASIS)
            if (Q <= NAGP(L)) then
               PHI_AREA(1:SZ2, Q, P) = BASIS
               DRPHI(1:SZ2, Q, P) = DBASIS(:, 1)
               DSPHI(1:SZ2, Q, P) = DBASIS(:, 2)
            else
               PHI_CORNER(:, Q - NAGP(L), P) = BASIS
            end if
         end do
         Deallocate (BASIS, DBASIS)
      end do
      Deallocate (VERT)

      !.....Evaluate the orthogonal basis at the edge gauss quadrature points

      NEDGS = 3

      do w = 1, ph
         P = w
         L = w
         SZ2 = (P + 2)*(P + 1)**(DIM - 1)/2
         Allocate (BASIS(SZ2), DBASIS(SZ2, DIM))

         !........Calculate entries for inverse mass stiffness matrix

         !........For triangular elements
         M = 1
         do J = 0, P
            do I = 0, J
               ireal = real(i,8)
               JJ = J - I
               jjreal = real(jj,8)
               M_INV(M, P) = ((2.D0*Ireal + 1.D0)*(2.D0*JJreal + 2.D0*Ireal + 2.D0)/4.D0)
               M = M + 1
            end do
         end do

         !........Loop over edges
         do II = 1, NEDGS
            !..........Loop over edge gauss points
            do Q = 1, NEGP(L)
               !..............Edge gauss point on the master triangle edge II
               if (II == 1) then
                  PT(1) = -XEGP(Q, L)
                  PT(2) = XEGP(Q, L)
               elseif (II == 2) then
                  PT(1) = -1.D0
                  PT(2) = -XEGP(Q, L)
               else
                  PT(1) = XEGP(Q, L)
                  PT(2) = -1.D0
               end if

               !..............Evaluate basis functions for specified element at current
               !..............point, order basis functions hierarchically
               call ORTHOGONAL_BASIS(ELEM, PT, P, DIM, BASIS, DBASIS)
               PHI_EDGE(:, Q, II, P) = BASIS
            end do

         end do
         Deallocate (BASIS, DBASIS)
      end do
      !***********************************************************************

      !.....Do the L2-projection of the initial conditions

      !hb = 0.D0
      !qx = 0.D0
      !qy = 0.D0
      !ze = 0.D0
      !ydub = 0.d0
      !hb1 = 0.D0
      !
      hb(1:dofh, :, 1) = hbo(1:dofh, :, 1)


      if (IHOT == 0) then
         ze(1:dofh, :, 1) = zeo(1:dofh, :, 1)
      end if

      ydub(1:dofh, :, 1) = ydubo(1:dofh, :)
      do chi = pl, ph
      end do
      !....if layers are on, distribute them evenly across the total bed load
      !....other approaches are clearly available, this is a simple choice
      !....adapt for higher order initial data


      DO J = 1, NE
         DPE_MIN(J) = MIN(DP(NM(J, 1)), DP(NM(J, 2)), DP(NM(J, 3)))
      END DO

      !.....Compute the values of the nodal basis functions at the
      !.....area gauss quadrature points, at every p level chi

      do chi = 1, ph
         do I = 1, NAGP(chi)
            PSI1(I, chi) = -1.D0/2.D0*(XAGP(I, chi) + YAGP(I, chi))
            PSI2(I, chi) = 1.D0/2.D0*(XAGP(I, chi) + 1.D0)
            PSI3(I, chi) = 1.D0/2.D0*(YAGP(I, chi) + 1.D0)
         end do
      end do

      !.....Store the derivatives of the (linear) nodal basis functions

      DRPSI(1) = -1.D0/2.D0
      DRPSI(2) = 1.D0/2.D0
      DRPSI(3) = 0.D0
      DSPSI(1) = -1.D0/2.D0
      DSPSI(2) = 0.D0
      DSPSI(3) = 1.D0/2.D0

      !.....Pre-compute the derivatives of the coordinate transformation for
      !.....each element

      DO J = 1, MNE

         !.....Retrieve the global node numbers for the element

         N1 = NM(J, 1)
         N2 = NM(J, 2)
         N3 = NM(J, 3)
         x1 = x(n1)
         y1 = y(n1)
         x2 = x(n2)
         y2 = y(n2)
         x3 = x(n3)
         y3 = y(n3)
         AREA = (X1 - X3)*(Y2 - Y3) + (X3 - X2)*(Y1 - Y3)
         area = area*.5d0

         !.....Compute the derivatives of the coordinate transformation

         DRDX(J) = 1.D0/AREA*(Y(N3) - Y(N1))
         DSDX(J) = 1.D0/AREA*(Y(N1) - Y(N2))

         DRDY(J) = 1.D0/AREA*(X(N1) - X(N3))
         DSDY(J) = 1.D0/AREA*(X(N2) - X(N1))

         !.......Compute elemental Coriolis and friction terms

         CORI_EL(J) = (CORIF(N1) + CORIF(N2) + CORIF(N3))/3.D0
         FRIC_EL(J) = (FRIC(N1) + FRIC(N2) + FRIC(N3))/3.D0

         !.......Pre-compute the bathymetry and the gradient of the bathymetry at
         !.......the quadrature points and compute volume of water

         DP_VOL(J, :) = 0.D0
         SFAC_ELEM(:, J, :) = 0.D0

         chi = 1
         area_quad: do I = 1, NAGP(chi) ! Area quadrature points

            BATH(I, J, chi) = 0.D0
            DBATHDX(I, J, chi) = 0.D0
            DBATHDY(I, J, chi) = 0.D0
            YELEM(chi) = 0.d0

            DO K = 1, (chi + 1)*(chi + 2)/2

               DPHIDX = DRPHI(K, I, chi)*DRDX(J) + DSPHI(K, I, chi)*DSDX(J)
               DPHIDY = DRPHI(K, I, chi)*DRDY(J) + DSPHI(K, I, chi)*DSDY(J)
               XFAC(K, I, J, chi) = M_INV(K, chi)*WAGP(I, chi)*DPHIDX
               YFAC(K, I, J, chi) = M_INV(K, chi)*WAGP(I, chi)*DPHIDY
               SRFAC(K, I, J, chi) = M_INV(K, chi)*WAGP(I, chi)* &
                                     PHI_AREA(K, I, chi)
               BATH(I, J, chi) = BATH(I, J, chi) + HB(K, J, 1)* &
                                 PHI_AREA(K, I, chi)
               YELEM(chi) = YELEM(chi) + YDUB(K, J, chi)* &
                            PHI_AREA(K, I, chi)

               IF (ICS == 1) THEN
                  SFAC_ELEM(I, J, chi) = 1.0D0
               ELSE
                  SFAC_ELEM(I, J, chi) = COS(SFEA0)/COS(YELEM(chi)/R)
               END IF

               DBATHDX(I, J, chi) = DBATHDX(I, J, chi) + HB(K, J, 1)*DPHIDX
               DBATHDY(I, J, chi) = DBATHDY(I, J, chi) + HB(K, J, 1)*DPHIDY
               DP_VOL(J, chi) = DP_VOL(J, chi) + WAGP(I, chi)*HB(K, J, 1)* &
                                PHI_AREA(K, I, chi)

            END DO

         END DO area_quad

         do chi = 1, ph
            DP_VOL(J, chi) = 0.25D0*AREAS(J)*DP_VOL(J, chi)
         end do

         do chi = 1, ph

            if (chi >= 1) then

               DO L = 1, 3
                  do I = 1, NEGP(chi) ! Edge quadrature points

                     BATHED(I, L, J, chi) = 0.D0
                     yed(chi) = 0.d0

                     DO K = 1, (chi + 1)*(chi + 2)/2

                        BATHED(I, L, J, chi) = BATHED(I, L, J, chi) + HB(K, J, 1)* &
                                               PHI_EDGE(K, I, L, chi)

                        YED(chi) = YED(chi) + YDUB(K, J, chi)* &
                                   PHI_EDGE(K, I, L, chi)

                        IF (ICS == 1) THEN
                           SFACED(I, L, J, chi) = 1.0d0
                        ELSE
                           SFACED(I, L, J, chi) = COS(SFEA0)/COS(YED(chi)/R)
                        END IF

                        EDGEQ(K, I, L, chi) = 2.0d0*M_INV(K, chi)* &
                                              PHI_EDGE(K, I, L, chi)*WEGP(I, chi)

                     END DO
                  end do
               END DO

            else

               DO L = 1, 3
                  do I = 1, NEGP(chi) ! Edge quadrature points

                     BATHED(I, L, J, chi) = 0.D0
                     yed(chi) = 0.d0

                     DO K = 1, (chi + 1)*(chi + 2)/2

                        BATHED(I, L, J, chi) = BATHED(I, L, J, chi) + HB(K, J, 1)* &
                                               PHI_EDGE(K, I, L, chi)

                        YED(chi) = YED(chi) + YDUB(K, J, chi)* &
                                   PHI_EDGE(K, I, L, chi)

                        IF (ICS == 1) THEN
                           SFACED(I, L, J, chi) = 1.0d0
                        ELSE
                           SFACED(I, L, J, chi) = COS(SFEA0)/COS(YED(chi)/R)
                        END IF

                        EDGEQ(K, I, L, chi) = 2.0d0*M_INV(K, chi)* &
                                              PHI_EDGE(K, I, L, chi)*WEGP(I, chi)

                     END DO
                  end do
               END DO

            end if

         end do

         !........Store bathymetry at triangular vertices and edge gauss points
         !........for wet-dry

         do chi = 1, ph

            DO I = 1, 3
               DP_NODE(I, J, chi) = DP(NM(J, I))
            END DO

         end do
      END DO

      DO I = 1, 3
         do chi = 1, ph
            DO K = 1, (chi + 1)*(chi + 2)/2
               PHI_CHECK(K, I, chi) = PHI_CORNER(K, I, chi)
            END DO
         end do
      END DO

      do chi = 1, ph
      end do
      !.....Integrate the basis functions

      PHI_INTEGRATED = 0.D0
      do chi = 1, ph
         DO I = 1, NAGP(chi)
            DO K = 1, (chi + 1)*(chi + 2)/2
               PHI_INTEGRATED(K, chi) = PHI_INTEGRATED(K, chi) + WAGP(I, chi)* &
                                        PHI_AREA(K, I, chi)
            end do
         END DO
      END DO
      !.....Wetting and drying is not turned on

      ! namo - disable this part on wet/dry

      wetflag = .true.

      NSTARTDRY = 0

      if (wetflag) then
         IF (NOLIFA == 0 .OR. NOLIFA == 1) THEN
            DO J = 1, MNE
               WDFLG(J) = 1
               !DOFS(J) = 3
            END DO

            !.....Wetting and drying is turned on but there are no dry nodes below
            !.....geoid

         ELSEIF (NOLIFA == 2 .AND. NSTARTDRY == 0) THEN

            DO J = 1, MNE

               !.........Check to see if there are initially any dry nodes

               !ZE1 = 0.D0
               !ZE2 = 0.D0
               !ZE3 = 0.D0

               ZE1 = ze(1, J, 1)
               ZE2 = ze(1, J, 1)
               ZE3 = ze(1, J, 1)
               IF (DP(NM(J, 1)) < H0) ZE1 = max(ze1, H0 - DP(NM(J, 1)))
               IF (DP(NM(J, 2)) < H0) ZE2 = max(ze2, H0 - DP(NM(J, 2)))
               IF (DP(NM(J, 3)) < H0) ZE3 = max(ze3, H0 - DP(NM(J, 3)))

               !.........If so set initial surface elevation values

               IF (abs((ZE1 + ZE2 + ZE3)/3.D0 - ze(1, J, 1)) >= 1d-12) THEN
                  IF (ze(1, J, 1) > (ZE1 + ZE2 + ZE3)/3.d0) THEN
                     ze(2, J, 1) = 0.d0
                     ze(3, J, 1) = 0.d0
                     ze(4:dofh, J, 1) = 0.D0 ! forced again for
                     ! transparency
                  ELSE
                     ze(1, J, 1) = (ZE1 + ZE2 + ZE3)/3.D0
                     ze(2, J, 1) = -1.D0/6.D0*(ZE1 + ZE2) + 1.D0/3.D0*ZE3
                     ze(3, J, 1) = -0.5D0*ZE1 + 0.5D0*ZE2
                     ze(4:dofh, J, 1) = 0.D0 ! forced again for
                     ! transparency
                  END IF

                  !............and set wet/dry flag (0 = dry, 1 = wet)

                  WDFLG(J) = 0
               ELSE
                  WDFLG(J) = 1
               END IF

            END DO

            !.....If there are dry nodes below geoid

         ELSEIF (NOLIFA == 2 .AND. NSTARTDRY == 1) THEN

            !.......Loop over elements

            DO J = 1, NE

               !........Retrieve global node numbers for element

               N1 = NM(J, 1)
               N2 = NM(J, 2)
               N3 = NM(J, 3)

               !........Check to see if nodes are initially dry

               ZE1 = 0.d0
               ZE2 = 0.d0
               ZE3 = 0.d0
               IF (int(STARTDRY(N1)) == 1) ZE1 = H0 - DP(N1)
               IF (DP(N1) < H0) ZE1 = H0 - DP(N1)
               IF (int(STARTDRY(N2)) == 1) ZE2 = H0 - DP(N2)
               IF (DP(N2) < H0) ZE2 = H0 - DP(N2)
               IF (int(STARTDRY(N3)) == 1) ZE3 = H0 - DP(N3)
               IF (DP(N3) < H0) ZE3 = H0 - DP(N3)

               IF (MODAL_IC == 3) THEN
                  IF (int(STARTDRY(N1)) == -88888) then
                     ZE1 = H0 - DP(N1)
                  else
                     ZE1 = STARTDRY(N1)
                  end if
                  IF (int(STARTDRY(N2)) == -88888) then
                     ZE2 = H0 - DP(N2)
                  else
                     ZE2 = STARTDRY(N2)
                  end if
                  IF (int(STARTDRY(N3)) == -88888) then
                     ZE3 = H0 - DP(N3)
                  else
                     ZE3 = STARTDRY(N3)
                  end if
               END IF

               !.........If so set initial surface elevation values

               IF (abs(ZE1 + ZE2 + ZE3) >= 0.d0) THEN
                  IF (ze(1, J, 1) > (ZE1 + ZE2 + ZE3)/3.d0) THEN
                     ze(2, J, 1) = 0.d0
                     ze(3, J, 1) = 0.d0
                     ze(4:dofh, J, 1) = 0.D0 ! forced again for
                     ! transparency
                  ELSE
                     ze(1, J, 1) = (ZE1 + ZE2 + ZE3)/3.D0
                     ze(2, J, 1) = -1.D0/6.D0*(ZE1 + ZE2) + 1.D0/3.D0*ZE3
                     ze(3, J, 1) = -0.5D0*ZE1 + 0.5D0*ZE2
                     ze(4:dofh, J, 1) = 0.D0 ! forced again for
                     ! transparency
                  END IF

                  !...........Set wet/dry flag (0 = dry, 1 = wet)

                  WDFLG(J) = 0
               ELSE
                  WDFLG(J) = 1
               END IF
            END DO
         END IF

         IF (MYPROC == 0) THEN
            print *, 'DONE'
            print *, ''
         END IF

      end if






      !.....Prep the slopelimiter

      IF (SLOPEFLAG /= 0) THEN
         IF (MYPROC == 0) THEN
            print *, 'Slope limiting prep begins, "kshanti"'
            print *, 'Using slope limiter ', SLOPEFLAG
            print *, 'H0 = ', H0
         END IF
         CALL ALLOC_SLOPELIM()
         CALL PREP_SLOPELIM()
         IF (MYPROC == 0) THEN
            print *, 'Finished'
         END IF
      END IF
      !--
      ! 2/1/24 - Hot starting Only works when everything is wet
      ! ETA2, UU2, and VV2 have been read from a hotstart file
      ! after the call to HOTSTART() in adcirc.F
      !H2 = eta2 + dp

      NOFF = WDFLG

      call modal_to_nodal(ze(:,:,1), ze_nodal(:,:,2))
      call modal_to_nodal(ze(:,:,1), ze_nodal(:,:,1))

   END SUBROUTINE PREP_DG

   SUBROUTINE CALC_NORMAL()

      !.....Use appropriate modules

      use mesh, only: X, Y, sfac

      IMPLICIT NONE

      !.....Declare local variables

      INTEGER :: i, n1, n2

      !.....Loop over the edges

      DO I = 1, NEDGES

         !.....Retrieve the node numbers for the given edge

         N1 = NEDNO(1, I)
         N2 = NEDNO(2, I)

         !.....Compute an average SFAC to adjust normal for CPP coordinates

         SAV = (SFAC(N1) + SFAC(N2))/2.d0

         !.....Compute the length of the given egde

         XLEN(I) = SQRT((Y(N2) - Y(N1))**2.D0 &
                        + (X(N2) - X(N1))**2.D0)

         !.....Compute the components of the normal vector

         !COSNX(I) = SAV*(Y(N2) - Y(N1))/XLEN(I)
         COSNX(I) = (Y(N2) - Y(N1))/XLEN(I)
         SINNX(I) = -(X(N2) - X(N1))/XLEN(I)
      END DO

      RETURN
   end subroutine CALC_NORMAL

   !
   !     SUBROUTINE  CREATE_EDGE_DATA.F
   !
   !     This program takes the original ADCIRC data sets given in files
   !     'fort.14' and 'fort.15' and generates edge based data structures
   !
   !     Written by: Srinivas Chippada
   !
   !     Turned into a subroutine by Clint Dawson, May 2002
   !
   !     Modifications for different boundary types and notational changes
   !     made by Ethan Kubatko, March 2005
   !
   !     Modifications for parallel runs
   !     made by Shintaro Bunya, Aug 2005
   !
   !     Bug fix
   !     made by Shintaro Bunya, Aug 26, 2005
   !
   !     Modifications to skip an edge on a barriar overlapping on
   !     the external boundary.  Boundary edge creation in a group
   !     used to be aborted when such an edge is found.
   !     made by Shintaro Bunya, Sep  1, 2005
   !
   !     Speed up in generating edge pairs
   !     made by Shintaro Bunya, Feb 26, 2006
   !
   !***********************************************************************

   SUBROUTINE CREATE_EDGE_DATA()

      !.....Use appropriate modules

      !USE GLOBAL
      use mod_sizes, only: myproc
      use mesh, only: NM, NE, neitabele, nneighele
      use boundaries, only: nvel, ibconn, nvell, nbou, nope, nvdll, nbdv, &
                            nbv, nbvv, lbcodei, ibtype_orig
      IMPLICIT NONE

      !.....Declare local variables

      INTEGER :: IED, JED, JJED, IEL, IEL1, IEL2, JJ1, JJ2
      !sb--
      INTEGER :: JEL, JJEL, ED_ID,   I, J, K
      !--
      INTEGER :: I1, I2,  II, LED(2, 3), n1, n2, n3
      INTEGER :: NERR, NN1, NN2
      INTEGER :: IERROR

      ! namo - for adcirc
      !nndel = nodele

      !.....Compute maximum number of edges

      MNED = 3*MNE

      !.....Allocate the edge data arrays

      CALL ALLOC_EDGES1()

      !.....Generate the edge connectivity

      DO J = 1, MNE
         EDFLG(1, J) = 0
         EDFLG(2, J) = 0
         EDFLG(3, J) = 0
         NELED(1, J) = 0
         NELED(2, J) = 0
         NELED(3, J) = 0
      END DO

      NEDNO(:, :) = 0
      NEDEL(:, :) = 0

      NEDGES = 0

      IF (MYPROC == 0) THEN
         PRINT *, 'CREATING EDGE PAIRS...'
      END IF

      DO IEL = 1, NE
         N1 = NM(IEL, 1)
         N2 = NM(IEL, 2)
         N3 = NM(IEL, 3)
         LED(1, 1) = N2
         LED(2, 1) = N3
         LED(1, 2) = N3
         LED(2, 2) = N1
         LED(1, 3) = N1
         LED(2, 3) = N2

         DO IED = 1, 3
            IF (EDFLG(IED, IEL) == 1) cycle

            I1 = LED(1, IED)
            I2 = LED(2, IED)

            NEDGES = NEDGES + 1
            ED_ID = NEDGES
            NELED(IED, IEL) = ED_ID
            NEDNO(1, ED_ID) = I1
            NEDNO(2, ED_ID) = I2
            NEDEL(1, ED_ID) = IEL
            EDFLG(IED, IEL) = 1

            DO JJEL = 1, nneighele(I1)
               JEL = neitabele(I1, JJEL)
               IF (JEL == IEL) cycle
               DO JED = 1, 3
                  J1 = NM(JEL, MOD(JED + 0, 3) + 1)
                  J2 = NM(JEL, MOD(JED + 1, 3) + 1)
                  IF (((J1 == I1) .AND. (J2 == I2)) .OR. &
                      ((J1 == I2) .AND. (J2 == I1))) THEN

                     IF (EDFLG(JED, JEL) == 1) THEN
                        PRINT *, 'POSSIBLE DUPLICATE ELEMENT'
                        PRINT *, 'MYPROC=', MYPROC
                        PRINT *, 'EL1=', JEL, ' EL2=', IEL, ', J1=', J1, ', J2=', J2
                        PRINT *, '  (CREATE_EDGE_DATA.F)'
                        PRINT *, 'EXECUTION WILL BE TERMINATED'
                        PRINT *, '! CHECK THE GRID CAREFULLY !'
                        PRINT *, '--------------------------------------'
                     ELSE

                        NELED(JED, JEL) = ED_ID
                        NEDEL(2, ED_ID) = JEL
                        EDFLG(JED, JEL) = 1
                        exit
                     END IF

                  END IF
               END DO
            end do
         end do
      end do

      DEALLOCATE (EDFLG)

      IF (MYPROC == 0) THEN
         PRINT *, 'DONE'
         PRINT *, ''
      END IF

      !.....An index to keep track of the edges

      DO I = 1, NEDGES
         NCOUNT(I) = -1
      END DO

      !.....Zero out internal edge counter and array

      NIEDS = 0
      NIEDN = 0

      !.....Zero out land (no-normal flow) edge counter and array

      NLEDS = 0
      NLEDN = 0

      !.....Zero out elevation specified open edge counter and array

      NEEDS = 0
      NEEDN = 0

      !.....Zero out flow specified open edge counter and array

      NFEDS = 0
      NFEDN = 0

      !.....Zero out the radiation edge counter and array

      NREDS = 0
      NREDN = 0

      !.....Zero out internal and external barrier counters and arrays

      NIBEDS = 0
      NEBEDS = 0

      NIBSEG = 0
      NEBSEG = 0

      NIBEDN = 0
      NEBEDN = 0
      NIBSEGN = 0
      NEBSEGN = 0

      !.....Find node pairs that are not edges of elements (eg. an internal
      !.....barrier against a land boundary)

      NOT_AN_EDGE = 0
      WEIR_BUDDY_NODE = 0
      DO II = 1, NVEL
         IF ((LBCODEI(II) == 4) .OR. (LBCODEI(II) == 24) .OR. &
             (LBCODEI(II) == 5) .OR. (LBCODEI(II) == 25)) THEN
            J1 = NBV(II) ! GLOBAL NODE NUMBER ON BACK SIDE OF BARRIER
            J2 = IBCONN(II) ! GLOBAL NODE NUMBER ON FRONT SIDE OF BARRIER
            DO K = 1, NBOU
               IF ((IBTYPE_ORIG(K) == 4) .OR. (IBTYPE_ORIG(K) == 24)) THEN
                  IF (WEIR_BUDDY_NODE(J1, 1) == 0) THEN
                     WEIR_BUDDY_NODE(J1, 1) = J2
                  ELSE
                     WEIR_BUDDY_NODE(J1, 2) = J2
                  END IF
               END IF
               IF ((IBTYPE_ORIG(K) == 0) .OR. (IBTYPE_ORIG(K) == 3) .OR. &
                   (IBTYPE_ORIG(K) == 2) .OR. (IBTYPE_ORIG(K) == 12) .OR. &
                   (IBTYPE_ORIG(K) == 13) .OR. (IBTYPE_ORIG(K) == 20) .OR. &
                   (IBTYPE_ORIG(K) == 22) .OR. (IBTYPE_ORIG(K) == 23)) THEN
                  DO IED = 1, NVELL(K) - 1
                     N1 = NBVV(K, IED)
                     N2 = NBVV(K, IED + 1)
                     IF ((N1 == J1) .OR. (N1 == J2)) THEN
                        IF ((N2 == J1) .OR. (N2 == J2)) THEN
                           NOT_AN_EDGE(N1) = 1
                           NOT_AN_EDGE(N2) = 1
                        END IF
                     END IF
                  END DO
               ELSEIF ((IBTYPE_ORIG(K) == 1) .OR. (IBTYPE_ORIG(K) == 11) .OR. &
                       (IBTYPE_ORIG(K) == 21)) THEN
                  DO IED = 1, NVELL(K) - 1
                     N1 = NBVV(K, IED)
                     N2 = NBVV(K, IED + 1)
                     IF ((N1 == J1) .OR. (N1 == J2)) THEN
                        IF ((N2 == J1) .OR. (N2 == J2)) THEN
                           NOT_AN_EDGE(N1) = 1
                           NOT_AN_EDGE(N2) = 1
                        END IF
                     END IF
                  END DO
               END IF
            END DO
         END IF
      end do

      !.....Find the interior edges

      DO I = 1, NEDGES
         IEL1 = NEDEL(1, I)
         IEL2 = NEDEL(2, I)
         IF ((IEL1 /= 0) .AND. (IEL2 /= 0)) THEN
            NIEDS = NIEDS + 1
            NIEDN(NIEDS) = I
            NCOUNT(I) = 0
         END IF
      END DO

      !.....Find elevation specified boundary edges

      DO K = 1, NOPE
         DO IED = 1, NVDLL(K) - 1
            N1 = NBDV(K, IED)
            N2 = NBDV(K, IED + 1)
            IERROR = 0
            DO JED = 1, NEDGES
               J1 = NEDNO(1, JED)
               J2 = NEDNO(2, JED)
               IF ((J1 == N1) .OR. (J1 == N2)) THEN
                  IF ((J2 == N1) .OR. (J2 == N2)) THEN
                     NEEDS = NEEDS + 1
                     NEEDN(NEEDS) = JED
                     NCOUNT(JED) = 4
                     IERROR = 1
                  END IF
               END IF
            END DO
            !sb-PDG1
#ifdef CMPI
            IF (IERROR == 0) THEN
               WRITE (16, *) &
                  'ERROR IN PROCESSING OPEN OCEAN BOUNDARY CONDITIONS'
            END IF
#else
            IF (IERROR == 0) THEN
               STOP 'ERROR IN PROCESSING OPEN OCEAN BOUNDARY CONDITIONS'
            END IF
#endif
            !--
         END DO
      end do

      !.....Find flux specified boundary edges

      ONE_OR_TWO = 1
      DO K = 1, NBOU
         !sb-
         DO IED = 1, NVELL(K) - 1
            !--
            N1 = NBVV(K, IED)
            N2 = NBVV(K, IED + 1)

            IERROR = 0
            DO JED = 1, NEDGES
               J1 = NEDNO(1, JED)
               J2 = NEDNO(2, JED)
               IF ((NOT_AN_EDGE(N1) == 1) .AND. (NOT_AN_EDGE(N2) == 1)) THEN
                  !              PRINT*,'NODES ',N1,' AND ',N2,' MAKE UP A BOUNDARY',
                  !     &                  'SEGMENT THAT IS NOT AN EDGE TO AN ELEMENT; ',
                  !sb-
                  !     &                  'THIS EDGE IS SKIPPED'
                  cycle
                  !--
               END IF
               IF ((N1 == J1) .OR. (N1 == J2)) THEN
                  IF ((N2 == J1) .OR. (N2 == J2)) THEN

                     IERROR = 1
                     NCOUNT(JED) = 1

                     !.....Determine the different boundary types

                     IF ((IBTYPE_ORIG(K) == 0) .OR. (IBTYPE_ORIG(K) == 10) .OR. &
                         (IBTYPE_ORIG(K) == 20)) THEN
                        NLEDS = NLEDS + 1
                        NLEDN(NLEDS) = JED
                     END IF

                     IF ((IBTYPE_ORIG(K) == 1) .OR. (IBTYPE_ORIG(K) == 11) .OR. &
                         (IBTYPE_ORIG(K) == 21)) THEN
                        NLEDS = NLEDS + 1
                        NLEDN(NLEDS) = JED
                     END IF

                     IF ((IBTYPE_ORIG(K) == 2) .OR. (IBTYPE_ORIG(K) == 12) .OR. &
                         (IBTYPE_ORIG(K) == 22)) THEN
                        NFEDS = NFEDS + 1
                        NFEDN(NFEDS) = JED
                     END IF

                     IF ((IBTYPE_ORIG(K) == 3) .OR. (IBTYPE_ORIG(K) == 13) .OR. &
                         (IBTYPE_ORIG(K) == 23)) THEN
                        NEBSEG = NEBSEG + 1
                        NEBEDS = NEBEDS + 1
                        NEBEDN(NEBEDS) = JED
                        NEBSEGN(NEBSEG) = JED
                     END IF

                     IF ((IBTYPE_ORIG(K) == 4) .OR. (IBTYPE_ORIG(K) == 14) .OR. &
                         (IBTYPE_ORIG(K) == 24)) THEN
                        NIBSEG = NIBSEG + 1
                        NIBEDS = NIBEDS + 1
                        NIBEDN(NIBEDS) = JED
                        NIBSEGN(1, NIBSEG) = JED

                        !.....Find the edge on the opposite side of the barrier

                        NN1 = BACKNODES(1, NIBSEG)
                        NN2 = BACKNODES(2, NIBSEG)
                        !                  if (myproc.eq.24) then
                        !                     write(200+myproc,*) jed,nn1,nn2
                        !                  endif
                        DO JJED = 1, NEDGES
                           JJ1 = NEDNO(1, JJED)
                           JJ2 = NEDNO(2, JJED)
                           IF ((NN1 == JJ1) .OR. (NN1 == JJ2)) THEN
                              IF ((NN2 == JJ1) .OR. (NN2 == JJ2)) THEN
                                 NIBEDS = NIBEDS + 1
                                 NIBEDN(NIBEDS) = JJED
                                 NIBSEGN(2, NIBSEG) = JJED
                                 NCOUNT(JJED) = 1
                                 ONE_OR_TWO(N1) = 2
                                 ONE_OR_TWO(N2) = 2
                              END IF
                           END IF
                        END DO
                        !                  if (nibsegn(2,nibseg).eq.0) then
                        !                     write(200+myproc,*) 'error in create_edge_data'
                        !                     write(200+myproc,*) myproc,nibseg,jed,nn1,nn2
                        !                  endif
                     END IF

                     IF ((IBTYPE_ORIG(K) == 30)) THEN
                        NREDS = NREDS + 1
                        NREDN(NREDS) = JED
                     END IF

                  END IF
               END IF
               !sb-
            END DO
            !--
            !sb-PDG1
#ifdef CMPI
            IF (IERROR == 0) THEN
               WRITE (16, *) 'NODE PAIR (', N1, ',', N2, ') IS NOT AN EDGE.'
               WRITE (16, *) 'ERROR IN PROCESSING LAND SEGMENT'
               WRITE (16, *) ''
            END IF
#else
            IF (IERROR == 0) then
               WRITE (*, *) 'NODE PAIR (', N1, ',', N2, ') IS NOT AN EDGE.'
               WRITE (*, *) ''
               WRITE (*, *) 'ERROR IN PROCESSING LAND SEGMENT'
               WRITE (*, *) ''
               !             STOP 'ERROR IN PROCESSING LAND SEGMENT'
            end if
#endif
            !--
         end do
      end do

      !.....Check the order of the nodes assigned to an edge - important in
      !.....the calculation of the unit normal

      DO I = 1, NEDGES
         N1 = NEDNO(1, I)
         N2 = NEDNO(2, I)
         IEL = NEDEL(1, I)
         IF ((N1 == NM(IEL, 2)) .AND. (N2 == NM(IEL, 1))) THEN
            WRITE (6, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            WRITE (16, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            STOP
         END IF
         IF ((N1 == NM(IEL, 3)) .AND. (N2 == NM(IEL, 2))) THEN
            WRITE (6, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            WRITE (16, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            STOP
         END IF
         IF ((N1 == NM(IEL, 1)) .AND. (N2 == NM(IEL, 3))) THEN
            WRITE (6, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            WRITE (16, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            STOP
         END IF
      END DO

      !.....Check for missing edges

      !sb-PDG1 modified
      NERR = NEDGES - (NIEDS + NLEDS + NEEDS + NFEDS + NIBEDS + NEBEDS + &
                       NREDS)

      IF (MYPROC == 0) THEN
         WRITE (6, *) '  '
         WRITE (6, *) 'TOTAL NO. OF EDGES = ', NEDGES
         WRITE (6, *) '  '
         WRITE (6, *) 'NO. OF INTERNAL (NON-BOUNDARY) EDGES = ', NIEDS
         WRITE (6, *) 'NO. OF NO-NORMAL FLOW EDGES = ', NLEDS
         WRITE (6, *) 'NO. OF NON-ZERO NORMAL FLOW EDGES = ', NFEDS
         WRITE (6, *) 'NO. OF ELEVATION SPECIFIED EDGES = ', NEEDS
         WRITE (6, *) 'NO. OF EXTERNAL BARRIER EDGES = ', NEBEDS
         WRITE (6, *) 'NO. OF INTERNAL BARRIER EDGES = ', NIBEDS
         WRITE (6, *) 'NO. OF RADIATION EDGES = ', NREDS
         WRITE (6, *) &
            '-----------------------------------------------------'
         WRITE (6, *) 'NO. OF MISSING EDGES = ', NERR
         WRITE (6, *) ''
      END IF
      WRITE (16, *) '  '
      WRITE (16, *) 'TOTAL NO. OF EDGES = ', NEDGES
      WRITE (16, *) '  '
      WRITE (16, *) 'NO. OF INTERNAL (NON-BOUNDARY) EDGES = ', NIEDS
      WRITE (16, *) 'NO. OF NO-NORMAL FLOW EDGES = ', NLEDS
      WRITE (16, *) 'NO. OF NON-ZERO NORMAL FLOW EDGES = ', NFEDS
      WRITE (16, *) 'NO. OF ELEVATION SPECIFIED EDGES = ', NEEDS
      WRITE (16, *) 'NO. OF EXTERNAL BARRIER EDGES = ', NEBEDS
      WRITE (16, *) 'NO. OF INTERNAL BARRIER EDGES = ', NIBEDS
      WRITE (16, *) 'NO. OF RADIATION EDGES = ', NREDS
      WRITE (16, *) &
         '-----------------------------------------------------'
      WRITE (16, *) 'NO. OF MISSING EDGES = ', NERR
      WRITE (16, *) ''

      DO I = 1, NEDGES
         IF (NCOUNT(I) < 0) THEN
            N1 = NEDNO(1, I)
            N2 = NEDNO(2, I)
            !sb-PDG1
#ifdef CMPI
            !          WRITE(6,*)' '
            !          WRITE(6,*)'EDGE ',I,' IS MADE UP OF NODES ',N1,' AND ',N2
            !          WRITE(6,*)'EDGE ',I, ' IS NEITHER AN INTERNAL NOR A BOUNDARY',
            !     &       'MAKE SURE IF THIS IS DUE TO THE DOMAIN DECOMPOSITION'
#else
            WRITE (16, *) ' '
            WRITE (16, *) 'EDGE', I, ',MADE UP OF NODES', N1, 'AND', N2, ', IS NOT'
            WRITE (16, *) 'AN INTERNAL(NON-BOUNDARY) EDGE OR A BOUNDARY EDGE'
            WRITE (16, *) 'ASSUMING EDGE', I, 'IS A NO-NORMAL FLOW EDGE !!!'
            !          STOP
#endif
            !--
            NLEDS = NLEDS + 1
            NLEDN(NLEDS) = I
         END IF
      END DO

      !.....Add internal barrier edges to land edge table for wet-dry
      !.....post-processing

      DO I = 1, NIBEDS
         NLEDN(NLEDS + I) = NIBEDN(I)
      END DO

      !.....Construct global edge to local edge (1,2, or 3) table

      NEDSD(:, :) = 0
      DO I = 1, MNED
         DO K = 1, 2
            IF (NEDEL(K, I) /= 0) THEN
               N1 = NELED(1, NEDEL(K, I))
               N2 = NELED(2, NEDEL(K, I))
               N3 = NELED(3, NEDEL(K, I))
               IF (N1 == I) NEDSD(K, I) = 1
               IF (N2 == I) NEDSD(K, I) = 2
               IF (N3 == I) NEDSD(K, I) = 3
            END IF
         END DO
      END DO

      RETURN
   END SUBROUTINE CREATE_EDGE_DATA

   !> Originally written by Ethan Kubatko (02-05-2010) for DG-SWEM.
   !> Area quadrature on the master triangle with vertices (-1,-1), (1,-1),
   !> (-1,1). Linear DG needs a rule exact for degree 2p = 2, so only the
   !> 3-point degree-2 rule (Stroud 1971) is kept; the higher-order, edge and
   !> square rules of the DG-SWEM version were removed.
   !> @param[in]  D      polynomial degree the rule must integrate (must be 2)
   !> @param[in]  REGION master element (must be 'TRIANGLE')
   !> @param[out] PTS    quadrature points (master coordinates)
   !> @param[out] WTS    quadrature weights
   !> @param[out] N      number of points (3)
   !> @param[in]  SZ2    first dimension of PTS and size of WTS (>= 3)
   !> @param[in]  SZ3    second dimension of PTS (2)
   SUBROUTINE QUADRATURE(D, REGION, PTS, WTS, N, SZ2, SZ3)
      IMPLICIT NONE
      INTEGER, intent(in) :: D, SZ2, SZ3
      CHARACTER(LEN=8), intent(in) :: REGION
      INTEGER, intent(out) :: N
      REAL(SZ), intent(inout) :: PTS(SZ2, SZ3)
      REAL(SZ), intent(inout) :: WTS(SZ2)

      REAL(SZ), PARAMETER :: AREA = 2.D0
      REAL(SZ) :: V1(2), V2(2), V3(2)
      REAL(SZ) :: A, B, C, W

      IF (REGION /= 'TRIANGLE' .OR. D /= 2 .OR. SZ2 < 3 .OR. SZ3 < 2) THEN
         PRINT *, 'ERROR: QUADRATURE supports only the degree-2 triangle rule'
         STOP
      END IF

      !.....Barycentric point (A, A, 1-2A) with multiplicity 3 and weight W
      A = 0.166666666666666D0
      W = 0.333333333333333D0

      !.....Vertices of the master triangular element
      V1 = [-1.D0, -1.D0]
      V2 = [1.D0, -1.D0]
      V3 = [-1.D0, 1.D0]

      !.....Transform the point and its rotations to master coordinates
      B = A
      C = 1.D0 - (A + B)
      PTS(1, 1) = V1(1)*A + V2(1)*B + V3(1)*C
      PTS(1, 2) = V1(2)*A + V2(2)*B + V3(2)*C
      WTS(1) = AREA*W
      PTS(2, 1) = V1(1)*B + V2(1)*C + V3(1)*A
      PTS(2, 2) = V1(2)*B + V2(2)*C + V3(2)*A
      WTS(2) = AREA*W
      PTS(3, 1) = V1(1)*C + V2(1)*A + V3(1)*B
      PTS(3, 2) = V1(2)*C + V2(2)*A + V3(2)*B
      WTS(3) = AREA*W
      N = 3
   END SUBROUTINE QUADRATURE

   !> Gauss-Lobatto-Legendre points and weights on [-1, 1], used for the edge
   !> integrals. The interior points are the eigenvalues of the
   !> Lobatto-modified Jacobi matrix (Golub-Welsch, found by QR iteration);
   !> the weights come from the Legendre recurrence. Based on
   !> quad_rules_general by Dylan Wood (03-10-2017), reduced to the Lobatto
   !> case with Legendre weight function, the only one DG continuity uses.
   !> @param[in]  n   number of points, including both endpoints (>= 3)
   !> @param[out] pts quadrature points, ascending
   !> @param[out] wts quadrature weights
   subroutine gauss_lobatto_legendre(n, pts, wts)
      implicit none
      integer, intent(in) :: n
      real(8), dimension(n), intent(out) :: pts, wts
      real(8), dimension(n) :: aj, bj
      real(8) :: Jac(n, n), eig(n)
      real(8), dimension(0:n + 1) :: polyo
      real(8) :: eps, jrl, ajp1, bjp1, x, prl, nrl
      integer :: j, m, k, nn, nin, p

      !.....Jacobi matrix of the Legendre polynomials (order k = n - 1),
      !.....modified in its last row/column so that +-1 are eigenvalues
      k = n - 1
      nn = k - 1
      nrl = real(nn, kind=8)
      Jac(:, :) = 0.0d0
      ajp1 = 0.0d0
      bjp1 = 4.0d0*(nrl + 1.0d0)*(nrl + 1.0d0) &
             *(nrl + 1.0d0) &
             /((2.0d0*nrl + 1.0d0) &
               *(2.0d0*nrl + 2.0d0) &
               *(2.0d0*nrl + 2.0d0))
      bjp1 = sqrt(bjp1)
      Jac(k + 1, k + 1) = ajp1
      Jac(k, k + 1) = bjp1
      Jac(k + 1, k) = bjp1
      nn = k + 1

      aj(1:k) = 0.0d0
      do j = 1, k - 1
         jrl = real(j, kind=8)
         bj(j) = jrl*jrl/(4.0d0*jrl*jrl - 1.0d0)
      end do
      bj(k) = 0.0d0
      bj(1:k) = sqrt(bj(1:k))
      do j = 1, k
         Jac(j, j) = aj(j)
      end do
      do j = 2, k
         Jac(j, j - 1) = bj(j - 1)
         Jac(j - 1, j) = bj(j - 1)
      end do

      !.....Points: eigenvalues by QR iteration, snapped to 0 and +-1
      eps = epsilon(aj(1))
      call QRdecomp(Jac, nn, eps, eig)
      pts(:) = eig(:)
      do j = 1, nn
         if (abs(pts(j)) < 1.0d-12) pts(j) = 0.0d0
      end do
      if (abs(pts(1) - (-1.0d0)) < 1.0d-12) pts(1) = -1.0d0
      if (abs(pts(nn) - 1.0d0) < 1.0d-12) pts(nn) = 1.0d0

      !.....Weights
      nin = nn - 2
      nrl = real(nin, kind=8)
      do m = 1, nn
         x = pts(m)
         if (m == 1) then
            wts(m) = 2.0d0/((nrl + 1.0d0)*(nrl + 2.0d0))
         elseif (m == nn) then
            wts(m) = wts(1)
         else
            polyo(0) = 1.0d0
            polyo(1) = x
            do p = 1, nin
               prl = real(p, kind=8)
               polyo(p + 1) = ((2.0d0*prl + 1.0d0)*x*polyo(p) - prl &
                               *polyo(p - 1))/(prl + 1.0d0)
            end do
            wts(m) = 2.0d0/((nrl + 1.0d0)*(nrl + 2.d0) &
                            *polyo(nin + 1)*polyo(nin + 1))
         end if
      end do
   end subroutine gauss_lobatto_legendre

   subroutine QRdecomp(A, n, eps, eig)
      !.....QR decomposition with shifting
      implicit none
      integer, intent(in)::n
      integer :: i, k
      real(8), dimension(n, n), intent(in):: A
      real(8), dimension(n, n) :: A2, oldA2, Q, QT, R, EYE
      real(8) :: res, sig, normA
      real(8), intent(in):: eps
      real(8), dimension(n) :: vec1, vec2
      real(8), dimension(n), intent(out)::eig

      EYE(:, :) = 0.0d0
      do i = 1, n
         EYE(i, i) = 1.0d0
      end do

      oldA2(:, :) = 1.0d0
      A2(:, :) = A(:, :)

      do while (DoIterate(A2, oldA2, eps, n))
         sig = 0.0d0
         do i = 1, n
            normA = 0.0d0
            do k = 1, n
               normA = normA + A2(i, k)*A2(i, k)
            end do
            normA = sqrt(normA)
            sig = max(normA, sig)
         end do

         oldA2(:, :) = A2(:, :)
         A2(:, :) = A2(:, :) - sig*EYE(:, :)

         Q(:, :) = A2(:, :)
         do i = 1, n
            do k = 1, i - 1
               vec1 = Q(:, i)
               vec2 = Q(:, k)
               call dotprod(vec1, vec2, n, res)
               Q(:, i) = Q(:, i) - res*Q(:, k)
            end do
            call dotprod(Q(:, i), Q(:, i), n, res)
            if (abs(res) < eps) res = eps
            Q(:, i) = Q(:, i)/sqrt(res)
         end do
         QT = transpose(Q)
         R = matmul(QT, A2)
         A2 = matmul(R, Q) + sig*EYE(:, :)
      end do

      do i = 1, n
         eig(i) = A2(i, i)
      end do
   end subroutine QRdecomp

   subroutine dotprod(vec1, vec2, n, prod)
      ! Compute the dot product of two vector inputs
      implicit none
      integer, intent(in) ::n
      integer :: i
      real(8), intent(in), dimension(n)::vec1, vec2
      real(8), intent(out) ::prod
      prod = 0.0d0
      do i = 1, n
         prod = prod + vec1(i)*vec2(i)
      end do

   end subroutine dotprod

   pure function DoIterate(A1, A2, eps, n)
      ! Evaluate whether or not to iterate QR decomp.
      implicit none
      integer, intent(in) ::n
      integer :: i, j
      real(8), intent(in), dimension(n, n)::A1, A2
      real(8), intent(in) ::eps
      logical::DoIterate

      DoIterate = .false.
      do i = 1, n
         do j = 1, n
            if (abs(abs(A1(i, j)) - abs(A2(i, j))) > eps) then
               DoIterate = .true.
               exit
            end if
         end do
      end do
      return

   end function DoIterate

   !
   !     Subroutine ORTHOGONAL_BASIS
   !
   !     Written by Ethan Kubatko (11-12-2009)
   !
   !     This subroutine evaluates the orthogonal basis functions and its
   !     derivatives at a given point for a 2D triangle, a 3D
   !     triangular prism, a 2D quadrilateral or a 3D
   !     hexahedral.  The recurrence relations used in the 2D triangle
   !     are from [1].
   !
   !-----------------------------------------------------------------------
   !
   !     Input:
   !     ------
   !       ELEM:    Element type (1 for Triangle 2 for Quad)
   !       PT:      Coordinate point (of dimension 2 or 3)
   !       D:       Polynomial degree of basis
   !       DIM:     Dimension (2 or 3)
   !
   !     Output:
   !     -------
   !       BASIS:  Array of length (D+2)*(D+1)**(DIM-1)/2 containing the
   !               values of the basis functions evaluated at PT.
   !       DBASIS: Array of size (D+2)*(D+1)**(DIM-1)/2 by DIM containing
   !               the values of the gradients of the basis functions
   !               evaluated at PT.
   !
   !-----------------------------------------------------------------------
   !
   !     Reference: [1] Robert C. Kirby, "Singularity-free evaluation of
   !                    collapsed-coordinate orthogonal polynomials", ACM
   !                    Transactions on Mathematical Software, Volume 37
   !                    Issue 1, January 2010, Article No. 5, Pages 5:1--
   !                    5:16.
   !
   !                    http://doi.acm.org/10.1145/1644001.1644006
   !
   !-----------------------------------------------------------------------
   !
   !     Only the 2D triangular (Dubiner) basis is kept; the quadrilateral
   !     and 3D bases of the DG-SWEM version were removed. ELEM must be 1
   !     and DIM must be 2.
   !
   !-----------------------------------------------------------------------

   SUBROUTINE ORTHOGONAL_BASIS(ELEM, PT, D, DIM, BASIS, DBASIS)

      IMPLICIT NONE

      !.....Declare subroutine input and output

      INTEGER, INTENT(IN)  :: D, DIM, ELEM
      REAL(8), INTENT(IN)  :: PT(DIM)
      REAL(8), INTENT(OUT) :: BASIS((D + 2)*(D + 1)**(DIM - 1)/2)
      REAL(8), INTENT(OUT) :: DBASIS((D + 2)*(D + 1)**(DIM - 1)/2, DIM)

      !.....Explicitly declare remaining variables

      INTEGER :: P, Q, R
      REAL(8) :: AQ, BQ, CQ, X, Y, preal, qreal
      REAL(8), DIMENSION(0:D, 0:D) :: PHI
      REAL(8), DIMENSION(0:D, 0:D, 2) :: DPHI
      REAL(8), DIMENSION((D + 2)*(D + 1)/2) :: PHI_2D
      REAL(8), DIMENSION((D + 2)*(D + 1)/2, 2) :: DPHI_2D

      !.....Check to make sure input is correct

      IF (D < 0) THEN
         PRINT *, '  ****** ERROR!!! D must be a positve integer *******  '
         PRINT *, '  Execution terminated in subroutine orthogonal_basis  '
         STOP
      ELSEIF ((DIM /= 2) .OR. (ELEM /= 1)) THEN
         PRINT *, '  ** ERROR!!! only 2D triangles (DIM=2, ELEM=1) **  '
         PRINT *, '  Execution terminated in subroutine orthogonal_basis  '
         STOP
      END IF

      !.....Assign X and Y coordinates

      X = PT(1)
      Y = PT(2)

      !.....Case D = 0

      IF (D == 0) THEN
         BASIS = 1.D0
         DBASIS = 0.D0
         RETURN
      END IF

      !-----------------------------------------------------------------------
      !
      !     2D Triangular basis
      !
      !-----------------------------------------------------------------------

         !.......First basis function and derivatives

         PHI(0, 0) = 1.D0
         DPHI(0, 0, 1) = 0.D0
         DPHI(0, 0, 2) = 0.D0

         !.......Second basis function and derivatives

         PHI(1, 0) = (1.D0 + 2.D0*X + Y)/2.D0
         DPHI(1, 0, 1) = 1.D0
         DPHI(1, 0, 2) = 1.D0/2.D0

         !.......Recurrence relations

         DO P = 1, D - 1
            preal = real(P,8)
            PHI(P + 1, 0) = (2.D0*Preal + 1.D0)/(Preal + 1.D0)*PHI(1, 0)*PHI(P, 0) &
                            - Preal/(Preal + 1.D0)*((1.D0 - Y)/2.D0)**2.D0*PHI(P - 1, 0)
            DPHI(P + 1, 0, 1) = (2.D0*Preal + 1.D0)/(Preal + 1.D0)*(DPHI(1, 0, 1)*PHI(P, 0) &
                                                            + PHI(1, 0)*DPHI(P, 0, 1)) &
                                - Preal/(Preal + 1.D0)*((1.D0 - Y)/2.D0)**2.D0*DPHI(P - 1, 0, 1)
            DPHI(P + 1, 0, 2) = (2.D0*Preal + 1.D0)/(Preal + 1.D0)*(DPHI(1, 0, 2)*PHI(P, 0) &
                                                            + PHI(1, 0)*DPHI(P, 0, 2)) &
                                - Preal/(Preal + 1.D0)*((Y - 1)/2 &
                                                *PHI(P - 1, 0) &
                                                + ((1.D0 - Y)/2.D0)**2.D0*DPHI(P - 1, 0, 2))
         END DO
         DO P = 0, D - 1
            preal = real(P,8)
            PHI(P, 1) = PHI(P, 0)*(1.D0 + 2.D0*Preal + (3.D0 + 2.D0*Preal)*Y)/2.D0
            DPHI(P, 1, 1) = DPHI(P, 0, 1)*(1.D0 + 2.D0*Preal + (3.D0 + 2.D0*Preal)*Y)/2.D0
            DPHI(P, 1, 2) = DPHI(P, 0, 2)*(1.D0 + 2.D0*Preal + (3.D0 + 2.D0*Preal)*Y)/2.D0 &
                            + PHI(P, 0)*(3.D0 + 2.D0*Preal)/2.D0
         END DO

         DO Q = 1, D - 1
            qreal = real(q,8)
            DO P = 0, D - Q - 1
               preal = real(p,8)
               AQ = (2.D0*Qreal + 2.D0 + 2.D0*Preal)*(2.D0*Qreal + 3.D0 + 2.D0*Preal)/(2.D0*Qreal + 2.D0) &
                    /(Qreal + 2.D0 + 2.D0*Preal)
               BQ = (2.D0*Preal + 1.D0)**2.D0*(2.D0*Qreal + 2.D0 + 2.D0*Preal)/ &
                    (2.D0*Qreal + 2.D0)/(2.D0*Qreal + 2.D0*Preal + 1.D0)/(Qreal + 2.D0 + 2.D0*Preal)
               CQ = (Qreal + 2.D0*Preal + 1.D0)*Qreal*(2.D0*Qreal + 3.D0 + 2.D0*Preal)/ &
                    (Qreal + 1.D0)/(Qreal + 2.D0 + 2.D0*Preal)/(2.D0*Qreal + 2.D0*Preal + 1.D0)
               PHI(P, Q + 1) = (AQ*Y + BQ)*PHI(P, Q) - CQ*PHI(P, Q - 1)
               DPHI(P, Q + 1, 1) = (AQ*Y + BQ)*DPHI(P, Q, 1) - CQ*DPHI(P, Q - 1, 1)
               DPHI(P, Q + 1, 2) = (AQ*Y + BQ)*DPHI(P, Q, 2) + AQ*PHI(P, Q) &
                                   - CQ*DPHI(P, Q - 1, 2)
            END DO
         END DO


      !.....Re-order basis functions hierarchically

      R = 1
      DO Q = 0, D
         DO P = 0, Q
            PHI_2D(R) = PHI(P, Q - P)
            DPHI_2D(R, 1) = DPHI(P, Q - P, 1)
            DPHI_2D(R, 2) = DPHI(P, Q - P, 2)
            IF (ABS(PHI_2D(R)) < 1.0d-15) PHI_2D(R) = 0.D0
            IF (ABS(DPHI_2D(R, 1)) < 1.0d-15) DPHI_2D(R, 1) = 0.D0
            IF (ABS(DPHI_2D(R, 2)) < 1.0d-15) DPHI_2D(R, 2) = 0.D0
            R = R + 1
         END DO
      END DO

      BASIS = PHI_2D
      DBASIS = DPHI_2D

      RETURN
   END SUBROUTINE ORTHOGONAL_BASIS

   !
   !     SUBROUTINE PREP_SLOPELIM()
   !
   !     This subroutine does preparatory stuff for the slope limiter
   !
   !     Written by Ethan Kubatko (07-13-2005)
   !     01-10-2011 - cem - adapted for slew of new limiters
   !     NOTE: This is a very expensive step and can be saved in a file
   !     for multiple runs; needs to be optimized still
   !
   !***********************************************************************

   SUBROUTINE PREP_SLOPELIM()

      !.....Use appropriate modules

      !namo - change neigh_elem to neightabele for now, not sure
      use mesh, only: NM, X, Y

      IMPLICIT NONE

      !.....Declare local variables

      INTEGER :: GED, i, j, n1, n2, n3

      Real(SZ), Allocatable :: tempmat(:, :), tempInv(:, :), tempag(:, :)
      Real(SZ), Allocatable :: AreaV_integral(:, :, :, :), A(:, :)
      Real(SZ), Allocatable :: Full_M_inv(:, :), temp_p(:, :), temp_t(:, :)
      Real(SZ), Allocatable :: Taylor_mass(:, :, :)

      Allocate (tempmat(dofh, dofh), tempInv(dofh, dofh), tempag(dofh, dofh))
      Allocate (AreaV_integral(MNE, 0:ph, 0:ph, 3), A(dofh, dofh))
      Allocate (Full_M_inv(dofh, dofh), temp_p(dofh, dofh))
      Allocate (Taylor_mass(MNE, dofh, dofh), temp_t(dofh, dofh))

      !.....Initialize SL3

      SL3 = 0

      !.....Loop over the elements

      DO J = 1, MNE

         !.....Retrieve the nodal coordinates of the given element

         N1 = NM(J, 1)
         N2 = NM(J, 2)
         N3 = NM(J, 3)

         !.....Compute the barycenter coordinates of the element and store

         XBC(J) = 1.D0/3.D0*(X(N1) + X(N2) + X(N3))
         YBC(J) = 1.D0/3.D0*(Y(N1) + Y(N2) + Y(N3))

         X1 = XBC(J)
         Y1 = YBC(J)

         !.....Loop over the edges to fnd the neighboring elements

         DO I = 1, 3

            !.....Retrieve the global edge number of the element for the given edge

            GED = NELED(I, J)

            !.....Retrieve the neighboring element number and store into an array

            EL_NBORS(I, J) = NEDEL(1, GED)

            IF (EL_NBORS(I, J) == J) EL_NBORS(I, J) = NEDEL(2, GED)

            !.....If the element has an edge that is on boundary go to next element
            !     sb-2007/07/27 commented out

            !     IF (EL_NBORS(I,J).EQ.0) GOTO 111

         END DO

         !.....Set the 4th neighbroing element equal to the first

         EL_NBORS(4, J) = EL_NBORS(1, J)

         !.....Now loop over the three edges of the element again

         DO I = 1, 3

            IF (EL_NBORS(I, J) == 0 .OR. EL_NBORS(I + 1, J) == 0) cycle

            !.....Compute the barycenter coordinates of two neighboring elements

            N1 = NM(EL_NBORS(I, J), 1)
            N2 = NM(EL_NBORS(I, J), 2)
            N3 = NM(EL_NBORS(I, J), 3)

            X2 = 1.D0/3.D0*(X(N1) + X(N2) + X(N3))
            Y2 = 1.D0/3.D0*(Y(N1) + Y(N2) + Y(N3))

            N1 = NM(EL_NBORS(I + 1, J), 1)
            N2 = NM(EL_NBORS(I + 1, J), 2)
            N3 = NM(EL_NBORS(I + 1, J), 3)

            X3 = 1.D0/3.D0*(X(N1) + X(N2) + X(N3))
            Y3 = 1.D0/3.D0*(Y(N1) + Y(N2) + Y(N3))

            !.....Compute the time independent planar constant

            SL3(I, J) = X1*(Y2 - Y3) + X2*(Y3 - Y1) + X3*(Y1 - Y2)

            IF (SL3(I, J) <= 0 .AND. SLOPEFLAG /= 0) then
               WRITE (16, *) 'WARNING. SL3(', I, ',', J, ') =', SL3(I, J), ' <= 0.', &
                  '    ELEMENT ', J, &
                  ' WILL NOT BE CONSIDERED IN SLOPE LIMITING.'
               WRITE (16, *)
               WRITE (*, *) 'WARNING. SL3(', I, ',', J, ') =', SL3(I, J), ' <= 0.', &
                  '    ELEMENT ', J, &
                  ' WILL NOT BE CONSIDERED IN SLOPE LIMITING.'
               WRITE (*, *)
               SL3(I, J) = 0.D0
            END IF

         END DO

      END DO

   END subroutine prep_slopelim

   pure function dg_basis(A) result(B)
     !! Compute the DG expansion of a given triple containing nodal values
     implicit none
     real(sz), intent(in) :: A(:)
     real(sz) :: B(3)

     real(sz) :: b1, b2, b3

     B(1) = 1.D0/3.D0*(A(1) + A(2) + A(3))
     B(2) = -1.D0/6.D0*(A(1) + A(2)) + 1.D0/3.D0*A(3)
     B(3) = -0.5D0*A(1) + 0.5D0*A(2)


   end function dg_basis


   subroutine modal_to_nodal(B, A)
     implicit none

     !! modal representation
     real(sz), intent(in) :: B(:,:)
     !! nodal representation
     real(sz), intent(inout) :: A(:,:)

     integer :: i, j

     do J = 1,MNE
       A(:,j) = 0.d0
       do i = 1,3
         A(1,j) = A(1,j) + PHI_CORNER(i,1,1)*B(i,j)
         A(2,j) = A(2,j) + PHI_CORNER(i,2,1)*B(i,j)
         A(3,j) = A(3,j) + PHI_CORNER(i,3,1)*B(i,j)
       end do
     enddo
     
   end subroutine modal_to_nodal
   

END MODULE DG
