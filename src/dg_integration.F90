
module dg_integration
   use mod_sizes, only: MNE, myproc
   use NodalAttributes, only: GeoidOffset, LoadGeoidOffset
   use global, only: noff, nodecode, uu1, vv1, qtime1, uu2, vv2, dtdp, nodes_lg
   use mesh, only: NM
   use DG, only: ZE, RHS_ZE, NEDSD, NEDEL, ATVD, BTVD, DTVD, NEEDN, QNPH_DG, QNAM_DG, &
                 NFEDN, WDFLG, COSNX, SINNX, XLEN, MAX_BOA_DT, neled, hb, nedno, u_modal, &
                 v_modal, niedn, phi_corner, efa_dg, emo_dg, nfeds, pa, dofh, needs, edgeq, xegp, wegp, &
                 m_inv, phi_edge, phi_area, xfac, yfac, bathed, sfaced, negp, bath, srfac, ncele, nagp, &
                 bath, dbathdx, dbathdy, sfac_elem, nrk, leq, nieds, nleq, prep_DG, &
                 nodal_to_modal, modal_to_nodal, ze_nodal, dg_basis, ocean_p_mode, &
                 ob_noadv, trace_node, front_noadv, front_node, adv_upwind, lim_skip_front, lim_wet_only, &
                 lim_noflat_tol, lim_noflat_keep
   use ADC_CONSTANTS, only: G
#ifdef CMPI
   use mpi_f08, only: MPI_Send, MPI_INTEGER, MPI_Barrier, MPI_Abort, MPI_Finalize, &
        MPI_COMM_WORLD
#endif

   implicit none

   private
   integer, parameter :: sz = 8
   real(sz) :: etratio, rampdg
   real(8) :: dg_time = 0.d0
      !! Model time (s) of the current DG step, for diagnostics
   integer :: trace_target = 0
      !! Local trace node; trace_node is set to it once dg_time >= trace_start
   real(8) :: trace_start = -huge(1.d0)
      !! ADCIRC_DG_TRACESTART: model time (s) at which tracing begins

   ! Mass-balance diagnostic, enabled at run time with ADCIRC_DG_MASSCHECK=1.
   ! Forward Euler (NRK=1) only. Writes dg_mass_balance.txt (rank 0 under MPI;
   ! sums over owned elements, reduced across ranks).
   logical :: mb_on = .false.
   integer :: mb_unit
   real(8), allocatable :: mb_edge_flux(:)
      !! Integrated normal mass flux across each edge, oriented NEDEL(1,:) -> NEDEL(2,:) (m^3/s)
   logical, allocatable :: mb_is_bnd(:)
      !! True for elevation- or flux-specified boundary edges
   real(8), allocatable :: mb_ze_old(:)
      !! Element-mean elevation at the start of the step
   real(8) :: mb_vol0 = 0.d0, mb_cum_inflow = 0.d0, mb_cum_rain = 0.d0
   ! Pressure-jump edges, eq. (4). Momentum is assembled over wet elements only
   ! (NCELE = NOFF, TotalArea = wet area), so the consistent jump term uses only
   ! edges interior to the wet region: edges with a dry neighbour are skipped.
   ! ADCIRC_DG_JUMPALL=1 restores the original behaviour (all interior edges).
   logical :: jump_skip_dry = .true.

   ! Lumped momentum area. With DG_CONT, wetdry.F (which normally updates TotalArea
   ! and MJU) is bypassed, so momentum_area recomputes both every step from NOFF,
   ! matching the elements Mom_Eqs_New_NC assembles (NCELE = NOFF).
   ! ADCIRC_DG_AREACHECK=1 logs how much they changed to dg_area_check.txt (serial).
   logical :: area_check_on = .false.
   integer :: area_unit

   ! Ocean-boundary pressure (EXPERIMENT, see ocean_p_mode in dg.F90).
   ! ADCIRC_DG_OCEANP=exact|dg|bjump; ADCIRC_DG_OCEANCHECK=1 logs the mismatch
   ! between DG vertex elevations and the specified elevation to dg_ocean_check.txt.
   logical :: ocean_check_on = .false.
   integer :: ocean_unit

   ! Mass-violation check (EXPERIMENT). By default INTERNAL_EDGE_HYDRO aborts
   ! when one edge's flux over the whole step DTDP would empty an element. For
   ! multi-stage SSP schemes that is too strict (stage substeps are shorter)
   ! and, for SSP(4,2)/(5,2), not the true condition either. With
   ! ADCIRC_DG_STAGECHECK=1 the per-edge check is off and stage_mean_depth_check
   ! aborts if any element's mean depth is <= 0 after a stage update: exact for
   ! any scheme, and looser than the per-edge check also for forward Euler.
   logical :: stage_check = .false.

   ! Interior-edge numerical flux (EXPERIMENT), ADCIRC_DG_FLUX=llf|llf_elem|upwind.
   ! All are F_avg.n - 0.5*a*[zeta] with a different dissipation speed a:
   !   llf (0, default): a = max over the in/ex states at each Gauss point of
   !       |u.n| + c, c = sqrt(g H (NY**2 + (NX SFAC)**2)) (unchanged).
   !   llf_elem (1): a = |u.n| + s_e max(c_K(in), c_K(ex)), with c_K = sqrt(g Hmax_K)
   !       from the largest vertex depth of element K (computed once per stage) and
   !       s_e = sqrt(max over the edge's Gauss points and sides of
   !       NY**2 + (NX SFAC)**2). An upper bound of llf's a, one sqrt per element
   !       instead of six per edge; on steep bathymetry the far vertex can make
   !       it several times llf's a, which lowers the stable dt (shinnecock:
   !       aborts at dt = 1.8 s, where llf runs).
   !   upwind (2): a = |u.n|. Velocity is the continuous CG field, so for
   !       nonlinear Cartesian runs this is the exact upwind flux (u.n) H_upwind
   !       of the continuity equation (linear runs, NLEQ = 0: a = 0, central
   !       flux). It drops the gravity-wave penalty on [zeta]: on shinnecock
   !       the elevation becomes rough at grid scale.
   ! Only the p = 1 interior-edge path; boundary edges always use llf.
   integer :: flux_mode = 0

   ! Per-routine wall-clock timers, ADCIRC_DG_TIMERS=1. The totals are printed
   ! (rank 0) at the last time step NT. Section tm_dg is the whole DG step.
   logical :: timers_on = .false.
   integer, parameter :: tm_pos = 1, tm_bnd = 2, tm_int = 3, tm_rhs = 4, tm_rk = 5, &
                         tm_lim = 6, tm_post = 7, tm_proj = 8, tm_dg = 9, &
                         tm_pjump = 10, tm_pwres = 11, tm_pm2n = 12, tm_parea = 13, tm_n = 13
   ! Sections 10-13 are parts of post_step (printed after the total)
   character(len=12), parameter :: tm_name(tm_n) = [character(len=12) :: &
      'pos_depth', 'bnd_edges', 'int_edges', 'rhs_area', 'rk_update', &
      'slopelim', 'post_step', 'proj_mom', 'DG total', &
      'post_jump', 'post_wres', 'post_m2n_ob', 'post_marea']
   real(8) :: tm_acc(tm_n) = 0.d0
   integer(8) :: tm_t0(tm_n) = 0

   public :: DG_HYDRO_TIMESTEP
contains

   subroutine DG_HYDRO_TIMESTEP(IT, timeh)
      !! Set `ETA1 := ETA2`, and
      !! compute `ETA2` at the next timestep using DG formulation

#ifdef CMPI
      use GLOBAL, only: dumy1, dumy2, &
                        DTDP, STATIM, RampExtFlux, NRAMP, DRampExtFlux, &
                        DRAMP, NFFR, NBFR, FTIMINC, QNIN1, QNIN2, &
                        ESBIN1, ESBIN2, ETA2, ETA1, noff
#else
      use GLOBAL, only: DTDP, STATIM, RampExtFlux, NRAMP, DRampExtFlux, &
                        DRAMP, NFFR, NBFR, FTIMINC, QNIN1, QNIN2, &
                        ESBIN1, ESBIN2, ETA2, ETA1, noff, nodecode, uu1, vv1
#endif
      use mod_sizes, only: MNE, mnp
      use DG, only : ze, rhs_ze
      use BOUNDARIES, only: NVEL, LBCODEI, NFLUXF, NOPE, NETA, NBD
      use GWCE, only: ETIME1, ETIME2, ETIMINC
#ifdef CMPI
      use MESSENGER_ELEM, only: updater_elem_mod
      use messenger, only: updateR, updatei
#endif
      use mesh, only: DP
      use dg_precipitation, only: set_rain_time

      implicit none
      integer, intent(in) :: IT
      !! Current time step number
      real(8), intent(in) :: timeh
      !! Current time in seconds (including reference time)

      integer :: timestepper, NQEDS
      integer :: I, J, K, KK, NBDI, IRK
      real(SZ) :: ARK, BRK, time_a, timedg, qtratio

      dg_time = timeh
      if (it == 1) then
         call prep_DG()
         call mass_check_init()
         block
            use DG, only: fluxtype
            character(len=8) :: v
            integer :: st
            call get_environment_variable('ADCIRC_DG_JUMPALL', v, status=st)
            jump_skip_dry = .not. (st == 0 .and. trim(v) == '1')
            call get_environment_variable('ADCIRC_DG_AREACHECK', v, status=st)
            area_check_on = (st == 0 .and. trim(v) == '1')
#ifdef CMPI
            area_check_on = .false.
#endif
            call get_environment_variable('ADCIRC_DG_OCEANP', v, status=st)
            if (st == 0) then
               select case (trim(v))
               case ('exact')
                  ocean_p_mode = 0
               case ('dg')
                  ocean_p_mode = 1
               case ('bjump')
                  ocean_p_mode = 2
               case default
                  write (*, *) 'ERROR: ADCIRC_DG_OCEANP must be exact, dg or bjump, got ', trim(v)
                  stop
               end select
            end if
            call get_environment_variable('ADCIRC_DG_TRACENODE', v, status=st)
            if (st == 0) read (v, *) trace_node
#ifdef CMPI
            ! Under MPI the trace node is a global (full-domain) node number.
            ! Only the rank on which it is resident traces it, using its local number.
            if (trace_node > 0) then
               k = trace_node
               trace_node = 0
               do i = 1, size(NODES_LG)
                  if (NODES_LG(i) == k) trace_node = i
               end do
               if (trace_node > 0) write (*, '(a,i9,a,i6,a,i8)') ' TRACE global node', k, &
                  ' is resident on proc', MYPROC, ' as local node', trace_node
            end if
#endif
            call get_environment_variable('ADCIRC_DG_TRACESTART', v, status=st)
            if (st == 0) read (v, *) trace_start
            trace_target = trace_node
            trace_node = 0
            call get_environment_variable('ADCIRC_DG_FRONTNOADV', v, status=st)
            front_noadv = (st == 0 .and. trim(v) == '1')
            call get_environment_variable('ADCIRC_DG_LIMSKIPFRONT', v, status=st)
            lim_skip_front = (st == 0 .and. trim(v) == '1')
            call get_environment_variable('ADCIRC_DG_LIMWETONLY', v, status=st)
            lim_wet_only = (st == 0 .and. trim(v) == '1')
            call get_environment_variable('ADCIRC_DG_LIMNOFLAT', v, status=st)
            if (st == 0 .and. len_trim(v) > 0) read (v, *) lim_noflat_tol
            call get_environment_variable('ADCIRC_DG_LIMNOFLAT_KEEP', v, status=st)
            if (st == 0) lim_noflat_keep = (trim(v) == '1')
            call get_environment_variable('ADCIRC_DG_ADVUPWIND', v, status=st)
            if (st == 0 .and. len_trim(v) > 0) then
               select case (trim(v))
               case ('0', 'off')
                  adv_upwind = 0
               case ('ob')
                  adv_upwind = 1
               case ('all')
                  adv_upwind = 2
               case default
                  write (*, *) 'ERROR: ADCIRC_DG_ADVUPWIND must be off, ob or all, got ', trim(v)
                  stop
               end select
            end if
            call get_environment_variable('ADCIRC_DG_FLUX', v, status=st)
            if (st == 0 .and. len_trim(v) > 0) then
               select case (trim(v))
               case ('llf')
                  flux_mode = 0
               case ('llf_elem')
                  flux_mode = 1
               case ('upwind')
                  flux_mode = 2
               case default
                  write (*, *) 'ERROR: ADCIRC_DG_FLUX must be llf, llf_elem or upwind, got ', trim(v)
                  stop
               end select
               if (flux_mode /= 0 .and. .not. (fluxtype == 2 .and. DOFH == 3 .and. NEGP(pa) == 3)) then
                  write (*, *) 'ERROR: ADCIRC_DG_FLUX=', trim(v), ' needs p = 1 with the LLF flux'
                  stop
               end if
               if (myproc == 0) write (*, '(2a)') ' DG: interior-edge flux ', trim(v)
            end if
            call get_environment_variable('ADCIRC_DG_OBNOADV', v, status=st)
            ob_noadv = (st == 0 .and. trim(v) == '1')
            call get_environment_variable('ADCIRC_DG_STAGECHECK', v, status=st)
            stage_check = (st == 0 .and. trim(v) == '1')
            call get_environment_variable('ADCIRC_DG_TIMERS', v, status=st)
            timers_on = (st == 0 .and. trim(v) == '1')
            call get_environment_variable('ADCIRC_DG_OCEANCHECK', v, status=st)
            ocean_check_on = (st == 0 .and. trim(v) == '1')
#ifdef CMPI
            ocean_check_on = .false.
#endif
            if (ocean_check_on) then
               open (newunit=ocean_unit, file='dg_ocean_check.txt', status='replace', action='write')
               write (ocean_unit, '(a,i2)') '# ocean_p_mode ', ocean_p_mode
               write (ocean_unit, '(a)') '# it time(s) max|zeta_dg-zeta_bc| rms|zeta_dg-zeta_bc| '// &
                  'node_of_max zeta_dg(node) zeta_bc(node)  (over ocean-edge vertices of wet elements, t^{n+1})'
            end if
            if (area_check_on) then
               open (newunit=area_unit, file='dg_area_check.txt', status='replace', action='write')
               write (area_unit, '(a)') '# it time(s) n_undivided n_mismatch max|u| node_maxu '// &
                  'TotalArea(node) wetArea(node) nodecode(node) n_wet_elem_of_node n_elem_of_node'
            end if
         end block
      end if
      if (trace_target > 0 .and. dg_time >= trace_start) trace_node = trace_target

      call tm_start(tm_dg)
      TIME_A = real(IT, 8)*DTDP + STATIM*86400.d0
      ! Rain for this step (rainStop); elem_rain/node_rain use it in the DG
      ! step, the mass check and momentum
      call set_rain_time(real(IT - 1, 8)*DTDP, real(DTDP, 8))

      eta1 = eta2
      ze_nodal(:,:,1) = ze_nodal(:,:,2)


      do i = 1,mnp
         if (isnan(uu1(i)) .or. isnan(vv1(i))) then
#ifdef CMPI
            write (*, *) 'PROC ', MYPROC, ' IS ABORTING, NAN VEL at timestep ', it
            call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
            print *, "nan in velocity at timestep ", it
            stop
#endif
         endif
      enddo

#ifdef CMPI
      !call UPDATER(UU1, VV1, DUMY2, 2)
      !call UPDATER_elem_mod(ze, ze, ze, 1, 1)
#endif
      call tm_start(tm_proj)
      call projectMomentum()
      call tm_stop(tm_proj)

      if (mb_on) call mass_check_begin()

!.....Begin RK time stepper

      do IRK = 1, NRK

         call tm_start(tm_pos)
         call positive_depth(it, irk)
         call nan_check(it, irk, irk, 'positive_depth')
         call tm_stop(tm_pos)
#ifndef NDEBUG
      call check_bathy(IT, irk)
      call check_element_depth(IT, irk)
      call check_edge_depth(IT, irk)
#endif
         ! Stage time t^n + c_irk*dt for the boundary forcing (DTVD(1) = 0, so
         ! forward Euler uses t^n)
         TIMEDG = TIME_A - DTDP + DTVD(IRK)*DTDP

!.....Compute the ramping

         RAMPDG = 1.d0
         RAMPExtFlux = 1.0d0
         if (NRAMP >= 1) then
            if (NRAMP == 1) then
               RAMPDG = tanh((2.d0*((real(IT, 8) - 1) + DTVD(IRK))*DTDP/86400.d0)/DRAMP)
               RAMPExtFlux = tanh((2.d0*((real(IT, 8) - 1) + DTVD(IRK))*DTDP/86400.d0)/DRAMPExtFlux)
            end if
            if (NRAMP == 2) then
               RAMPDG = tanh((2.d0*((real(IT, 8) - 1) + DTVD(IRK))*DTDP/86400.d0)/DRAMP)
               RAMPExtFlux = tanh((2.d0*((real(IT, 8) - 1) + DTVD(IRK))*DTDP/86400.d0)/DRAMPExtFlux)
            end if
            if (NRAMP == 3) then
               write (*, *) 'NRAMP = 3 not supported '
               stop
            end if
         end if

!.......For non-periodic flux bcs (fort.20)
         ! Copy this from timestep.F
         if (NFLUXF == 1) then
            if ((NFFR == 0) .or. (NFFR == -1)) then
               QTRATIO = (TIMEDG - QTIME1)/FTIMINC
               NQEDS = 0
               do I = 1, NVEL
                  if ((LBCODEI(I) == 2) .or. (LBCODEI(I) == 12) .or. (LBCODEI(I) == 22)) then
                     NQEDS = NQEDS + 1
                     if (NQEDS <= NFEDS) then
                        QNAM_DG(1, NQEDS, 1) = RAMPDG*(QNIN1(I) + QTRATIO*(QNIN2(I) - QNIN1(I)))
                        QNPH_DG(1, NQEDS, 1) = 0.d0
                        QNAM_DG(1, NQEDS, 2) = RAMPDG*(QNIN1(I + 1) + QTRATIO*(QNIN2(I + 1) - QNIN1(I + 1)))
                        QNPH_DG(1, NQEDS, 2) = 0.d0
                     end if
                  end if
               end do
            end if

         end if ! NFLUXF

!........For non-periodic elevation BCs (fort.19). Will be used in ocean_edge_hydro

         if ((NBFR == 0) .and. (NOPE > 0)) then
            if (TIME_A > ETIME2) then
               ETIME1 = ETIME2
               ETIME2 = ETIME1 + ETIMINC
               do J = 1, NETA
                  ESBIN1(J) = ESBIN2(J)
                  read (19, *) ESBIN2(J)
               end do
            end if
            ETRATIO = (TIMEDG - ETIME1)/ETIMINC
            do I = 1, NETA
               NBDI = NBD(I)
               ETA2(NBDI) = RAMPDG*(ESBIN1(I) + ETRATIO*(ESBIN2(I) - ESBIN1(I)))
            end do
         end if
         if (LoadGeoidOffset) then
            do I = 1, NETA
               ETA2(NBD(I)) = ETA2(NBD(I)) + GeoidOffset(NBD(I))
            end do
         end if

         call tm_start(tm_bnd)
         if (NFEDS > 0) call FLOW_EDGE_HYDRO(irk, timedg)

         if (NEEDS > 0) call OCEAN_EDGE_HYDRO(IRK, timedg, rampdg)
         call tm_stop(tm_bnd)

         call tm_start(tm_int)
         call INTERNAL_EDGE_HYDRO(IRK)
         call tm_stop(tm_int)

         call tm_start(tm_rhs)
         call RHS_DG_HYDRO(IRK)
         call tm_stop(tm_rhs)

!.......SSP Runge-Kutta Time Scheme
         call tm_start(tm_rk)

         do I = 1, IRK
            ARK = ATVD(IRK, I)
            BRK = BTVD(IRK, I)*DTDP
            do J = 1, MNE
               do K = 1, DOFH
                  ZE(K, J, IRK + 1) = ZE(K, J, irk + 1) + ARK*ZE(K, J, I) + BRK*RHS_ZE(K, J, I)
               end do
            end do
         end do

#ifdef CMPI
         call updater_elem_mod(ZE, ZE, ZE, IRK + 1, 1)
#endif
         call nan_check(it, irk, irk + 1, 'flux update')
         if (stage_check) call stage_mean_depth_check(it, irk)
         call tm_stop(tm_rk)

         call tm_start(tm_lim)
         call slopelimiter(IRK)
         call nan_check(it, irk, irk + 1, 'slope limiter')

#ifdef CMPI
         call updater_elem_mod(ZE, ZE, ZE, IRK + 1, 1)
#endif
         call tm_stop(tm_lim)
      end do ! IRK = NRK

!.....RK stage calculations done. Set the new state as the last RK stage
      call tm_start(tm_post)
      ! Also store the previous timestep in ze0
      do J = 1, MNE
         do K = 1, DOFH
            ZE(K, J, 1) = ZE(K, J, NRK + 1)
         end do
      end do
      call tm_start(tm_pjump)
      call jump_EDGE_HYDRO(1)
      call tm_stop(tm_pjump)

      if (mb_on) call mass_check_end(IT, real(IT, 8)*DTDP)

!.....Zero out the RK stage arrays
      do KK = 2, NRK + 1
         do J = 1, MNE
            do K = 1, DOFH
               ZE(K, J, KK) = 0.d0
               RHS_ZE(K, J, KK - 1) = 0.d0
            end do
         end do
      end do

      call tm_start(tm_pwres)
      call write_results()

#ifdef CMPI
      call UPDATER(ETA2, uu1, vv1, 3)
#endif
      call tm_stop(tm_pwres)



      call tm_start(tm_pm2n)
      call modal_to_nodal(ze(:,:,1), ze_nodal(:,:,2))
      call computeOceanPressure(timeh, .false.)
      if (ocean_p_mode == 2 .or. ocean_check_on) call ocean_pressure_jump(IT, real(IT, 8)*DTDP)
      call tm_stop(tm_pm2n)

      call tm_start(tm_parea)
      call momentum_area(IT, real(IT, 8)*DTDP)
      call tm_stop(tm_parea)
      call tm_stop(tm_post)
      if (trace_node > 0) then
         do j = 1, MNE
            do k = 1, 3
               if (NM(j, k) /= trace_node) cycle
               write (*, '(a,i8,i7,i2,a,es11.3,a,3es11.3)') ' TRACE dg it,el,noff', it, j, noff(j), &
                  '  H(node)', ze_nodal(k, j, 2) + DP(trace_node), '  H(vertices)', &
                  (ze_nodal(i, j, 2) + DP(NM(j, i)), i = 1, 3)
            end do
         end do
      end if
      call tm_stop(tm_dg)
      call tm_report(it)

   end subroutine DG_HYDRO_TIMESTEP

   subroutine nan_check(it, irk, stage, where)
      !! Abort with the state of the first element whose elevation modes in
      !! ZE(:,:,stage) are NaN, naming the step that produced them.
      use mesh, only: DP
      implicit none
      integer, intent(in) :: it, irk, stage
      character(*), intent(in) :: where
      integer :: j, k, n
      do j = 1, MNE
         if (.not. any(isnan(ZE(1:DOFH, j, stage)))) cycle
         write (*, '(a,i8,a,i2,3a,i8)') ' ERROR: NaN elevation at step', it, ' stage', irk, &
            ' after ', where, ', element', j
         write (*, '(a,i2,a,3es13.5)') '  wdflg', wdflg(j), '  ZE(:,stage)', ZE(1:3, j, stage)
         write (*, '(a,3es13.5)') '  ZE(:,irk) at stage start', ZE(1:3, j, irk)
         do k = 1, 3
            n = NM(j, k)
            write (*, '(a,i8,a,es12.4,a,2es12.4,a,es12.4)') '  node', n, '  dp', DP(n), &
               '  u,v', uu1(n), vv1(n), '  ze_nodal(old)', ze_nodal(k, j, 1)
         end do
#ifdef CMPI
         call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
         stop
#endif
      end do
   end subroutine nan_check

   subroutine tm_start(k)
      !! Start timer section k (ADCIRC_DG_TIMERS=1)
      integer, intent(in) :: k
      if (timers_on) call system_clock(tm_t0(k))
   end subroutine tm_start

   subroutine tm_stop(k)
      !! Add the time since tm_start(k) to section k
      integer, intent(in) :: k
      integer(8) :: t1, rate
      if (.not. timers_on) return
      call system_clock(t1, rate)
      tm_acc(k) = tm_acc(k) + real(t1 - tm_t0(k), 8)/real(rate, 8)
   end subroutine tm_stop

   subroutine tm_report(it)
      !! Print the timer totals at the last time step (rank 0)
      use global, only: NT
      integer, intent(in) :: it
      integer :: k
      if (.not. timers_on .or. it /= NT .or. myproc /= 0) return
      write (*, '(a,i9,a)') ' DG timers (s) over', it, ' steps:'
      do k = 1, tm_n
         write (*, '(3x,a12,f12.3,f8.1,a)') tm_name(k), tm_acc(k), 100.d0*tm_acc(k)/max(tm_acc(tm_dg), 1.d-30), '%'
      end do
      flush (6)
   end subroutine tm_report

   subroutine stage_mean_depth_check(it, irk)
      !! ADCIRC_DG_STAGECHECK=1: abort if the Shu-Osher update of stage irk left
      !! any element with mean depth ZE(1)+HB(1) <= 0. The positive-depth
      !! operator cannot repair a negative mean (it would abort at the next
      !! stage), so this is the exact positivity condition for any SSP scheme.
      use mesh, only: AREAS
      implicit none
      integer, intent(in) :: it, irk
      integer :: j
      do j = 1, MNE
         if (ZE(1, j, irk + 1) + HB(1, j, 1) > 0.d0) cycle
         write (*, '(a,i8,a,i2,a,es14.6,a,i9)') ' ERROR: negative mean depth at step', it, &
            ' stage', irk, '  t=', dg_time, '  element', j
         write (*, '(a,es12.4,a,es12.4,a,i2,a,es12.4)') '  mean H after stage', &
            ZE(1, j, irk + 1) + HB(1, j, 1), '  before', ZE(1, j, irk) + HB(1, j, 1), &
            '  wdflg', wdflg(j), '  area', AREAS(j)
         flush (6)
#ifdef CMPI
         call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
         stop
#endif
      end do
   end subroutine stage_mean_depth_check

   subroutine ocean_pressure_jump(it, t)
      !! For ocean_p_mode == 2, add the boundary analogue of the eq. (4) jump term
      !! on elevation-specified edges, with zeta_bc as the exterior trace:
      !!   jumpX/Y(node) += n * int_e phi_node (zeta_h - zeta_bc) ds.
      !! Both traces are linear along the edge, so with vertex differences d1, d2
      !! the integrals are L*(2 d1 + d2)/6 and L*(d1 + 2 d2)/6 (what the 3-point
      !! Gauss rule in jump_EDGE_HYDRO gives). Must run after computeOceanPressure
      !! (ETA2 at ocean nodes = specified elevation at t^{n+1}) and after
      !! ze_nodal(:,:,2) is updated. Optionally logs the vertex mismatch.
      use global, only: ETA2
      use DG, only: jumpX, jumpY
      implicit none
      integer, intent(in) :: it
      real(8), intent(in) :: t
      integer :: L, GED, el, n1, n2, k1, k2, imax, nsamp
      real(8) :: d1, d2, nx, ny, elen, dmax, ssq, zdg_max, zbc_max

      dmax = -1.d0
      ssq = 0.d0
      nsamp = 0
      imax = 0
      zdg_max = 0.d0
      zbc_max = 0.d0
      do L = 1, NEEDS
         GED = NEEDN(L)
         el = NEDEL(1, GED)
         if (WDFLG(el) /= 1) cycle
         n1 = NEDNO(1, GED)
         n2 = NEDNO(2, GED)
         k1 = findloc(NM(el, :), n1, dim=1)
         k2 = findloc(NM(el, :), n2, dim=1)
         d1 = ze_nodal(k1, el, 2) - ETA2(n1)
         d2 = ze_nodal(k2, el, 2) - ETA2(n2)
         if (ocean_p_mode == 2) then
            nx = COSNX(GED)
            ny = SINNX(GED)
            elen = XLEN(GED)
            jumpX(n1) = jumpX(n1) + nx*elen*(2.d0*d1 + d2)/6.d0
            jumpX(n2) = jumpX(n2) + nx*elen*(d1 + 2.d0*d2)/6.d0
            jumpY(n1) = jumpY(n1) + ny*elen*(2.d0*d1 + d2)/6.d0
            jumpY(n2) = jumpY(n2) + ny*elen*(d1 + 2.d0*d2)/6.d0
         end if
         if (ocean_check_on) then
            ssq = ssq + d1*d1 + d2*d2
            nsamp = nsamp + 2
            if (abs(d1) > dmax) then
               dmax = abs(d1); imax = n1
               zdg_max = ze_nodal(k1, el, 2); zbc_max = ETA2(n1)
            end if
            if (abs(d2) > dmax) then
               dmax = abs(d2); imax = n2
               zdg_max = ze_nodal(k2, el, 2); zbc_max = ETA2(n2)
            end if
         end if
      end do
      if (ocean_check_on .and. nsamp > 0) then
         write (ocean_unit, '(i8,1x,es14.6,2(1x,es12.4),1x,i7,2(1x,es13.5))') &
            it, t, dmax, sqrt(ssq/nsamp), imax, zdg_max, zbc_max
         if (mod(it, 100) == 0) flush (ocean_unit)
      end if
   end subroutine ocean_pressure_jump

   subroutine momentum_area(it, t)
      !! Set TotalArea and MJU (used to normalize the lumped CG momentum load
      !! vector) from the elements Mom_Eqs_New_NC actually assembles (NCELE = NOFF).
      !! This is what totalAreaCalc/wetdry.F do for the GWCE path. With
      !! ADCIRC_DG_AREACHECK=1, first log how far the old values were off.
      use mesh, only: TotalArea, MJU, areas, NE
      use mod_sizes, only: mnp
#ifdef CMPI
      use messenger, only: updateR
      use global, only: dumy1, dumy2
#endif
      implicit none
      integer, intent(in) :: it
      real(8), intent(in) :: t
      real(8), allocatable, save :: wet_area(:)
      integer, allocatable, save :: n_wet(:), n_all(:)
      integer :: ie, k, n, i, imax, n_undiv, n_mis
      real(8) :: s, smax

      if (.not. allocated(wet_area)) allocate (wet_area(mnp), n_wet(mnp), n_all(mnp))
      wet_area = 0.d0
      n_wet = 0
      n_all = 0
      do ie = 1, NE
         do k = 1, 3
            n = NM(ie, k)
            n_all(n) = n_all(n) + 1
            if (noff(ie) == 1) then
               wet_area(n) = wet_area(n) + 0.5d0*areas(ie)
               n_wet(n) = n_wet(n) + 1
            end if
         end do
      end do

      if (area_check_on) then
         n_undiv = 0
         n_mis = 0
         smax = -1.d0
         imax = 1
         do i = 1, mnp
            if (wet_area(i) > 0.d0) then
               if (TotalArea(i) == 0.d0) n_undiv = n_undiv + 1
               if (abs(TotalArea(i) - wet_area(i)) > 1.d-12*wet_area(i)) n_mis = n_mis + 1
            end if
            s = hypot(uu1(i), vv1(i))
            if (s > smax) then
               smax = s
               imax = i
            end if
         end do
         ! uu1 here is the velocity from the previous momentum solve. TotalArea is
         ! still the value that solve used; n_mismatch counts nodes whose wet area
         ! changed during this step's DG update.
         write (area_unit, '(i8,1x,es14.6,2(1x,i7),1x,es12.4,1x,i7,2(1x,es12.4),3(1x,i3))') &
            it, t, n_undiv, n_mis, smax, imax, TotalArea(imax), wet_area(imax), &
            nodecode(imax), n_wet(imax), n_all(imax)
         if (mod(it, 100) == 0) flush (area_unit)
      end if

      TotalArea(1:mnp) = wet_area
      MJU(1:mnp) = max(n_wet, 1)
      if (.not. allocated(front_node)) allocate (front_node(mnp))
      front_node = (n_wet > 0 .and. n_wet < n_all)
#ifdef CMPI
      call updateR(TotalArea, dumy1, dumy2, 1)
#endif
   end subroutine momentum_area

   

   subroutine FLOW_EDGE_HYDRO(irk, timedg)

      use mod_sizes, only: mnffr
      use mesh, only: areas
      use global, only: nffr, fper, famig, fface, fff

      implicit none

      integer, intent(in) :: irk
      real(sz), intent(in) :: timedg

      integer :: L, LED, GED, i, k, jj, el_in, ncyc
      real(sz) :: q_n_ext, q_t_ext, argj, rff, qnam_gp, qnph_gp, arg
      real(SZ) :: TX, TY
      real(SZ) :: W_IN
      real(sz) :: ze_in, ze_ex, qx_in, qx_ex, qy_in, qy_ex, &
                  hb_in, hb_ex, sfac_in, sfac_ex, nx, ny
      real(sz) :: f_hat

      do 1000 L = 1, NFEDS

!.....Retrieve the global and local edge number

         GED = NFEDN(L)
         LED = NEDSD(1, GED)

!.....Retrieve the element to which the edge belongs

         EL_IN = NEDEL(1, GED)

!.....If the element is dry then skip the edge calculation

         if (WDFLG(EL_IN) == 0) goto 1000

!.....Retrieve the components of the normal vector to the edge

         NX = COSNX(GED)
         NY = SINNX(GED)

!.....Set the components for the tangential vector to the edge

         TX = -NY
         TY = NX

!.....Compute ZE, QX, QY, and HB at each edge Gauss quadrature point

         do I = 1, 3

            ZE_IN = 0.d0
            QX_IN = 0.d0
            QY_IN = 0.d0

            ZE_EX = 0.d0
            QX_EX = 0.d0
            QY_EX = 0.d0

            HB_IN = 0.d0
            SFAC_IN = SFACED(I, LED, EL_IN, pa)

!.....Compute the specified flow boundaries for the exterior state

            Q_N_EXT = 0.d0
            do JJ = 1, MNFFR
               if (NFFR == 0) then
                  ARGJ = 0.d0
                  RFF = RAMPDG
               elseif (abs(FPER(JJ)) <= 1d-15) then
                  NCYC = 0
                  ARGJ = FAMIG(JJ)*(TIMEDG - real(NCYC, 8)*FPER(JJ)) + FFACE(JJ)
                  RFF = FFF(JJ)*RAMPDG
               else
                  NCYC = int(TIMEDG/FPER(JJ))
                  ARGJ = FAMIG(JJ)*(TIMEDG - real(NCYC, 8)*FPER(JJ)) + FFACE(JJ)
                  RFF = FFF(JJ)*RAMPDG
               end if

               QNAM_GP = 0.5d0*(QNAM_DG(JJ, L, 1) + QNAM_DG(JJ, L, 2)) + &
                         0.5d0*(QNAM_DG(JJ, L, 2) - QNAM_DG(JJ, L, 1))*XEGP(I, PA)
               QNPH_GP = 0.5d0*(QNPH_DG(JJ, L, 1) + QNPH_DG(JJ, L, 2)) + &
                         0.5d0*(QNPH_DG(JJ, L, 2) - QNPH_DG(JJ, L, 1))*XEGP(I, PA)

               ARG = ARGJ - QNPH_GP

               Q_N_EXT = Q_N_EXT + QNAM_GP*RFF*cos(ARG)
               Q_T_EXT = 0.d0

               QX_EX = -(TY*Q_N_EXT - NY*Q_T_EXT)/(NX*TY - NY*TX)
               QY_EX = -(-TX*Q_N_EXT + NX*Q_T_EXT)/(NX*TY - NY*TX)

            end do

!.....Compute the solution at the interior state

            do K = 1, 3
               ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, I, LED, pa)
               HB_IN = HB_IN + HB(K, EL_IN, 1)*PHI_EDGE(K, I, LED, pa)
            end do

            qy_ex = qy_ex/(hb_in + ze_in)
            qx_ex = qx_ex/(hb_in + ze_in)

!.....Set the exterior bed and surface elevation equal to the interior

            ZE_EX = ZE_IN
            HB_EX = HB_IN
            SFAC_EX = SFAC_IN

            f_hat = numerical_flux(ZE_IN, ZE_EX, HB_IN, HB_EX, qx_ex, qy_ex, &
                             qx_ex, qy_ex, NX, NY, SFAC_IN, SFAC_EX)
            if (mb_on) mb_edge_flux(GED) = mb_edge_flux(GED) + 0.5d0*XLEN(GED)*WEGP(I, pa)*F_HAT

!.....Compute the edge integral

            do K = 1, 3

               W_IN = 2.d0*M_INV(K, pa)/AREAS(EL_IN)*XLEN(GED)* &
                      PHI_EDGE(K, I, LED, pa)*WEGP(I, pa)

               RHS_ZE(K, EL_IN, IRK) = RHS_ZE(K, EL_IN, IRK) - W_IN*F_HAT

            end do

         end do

1000     continue

         end subroutine FLOW_EDGE_HYDRO
!
         subroutine jump_EDGE_HYDRO(IRK)
            !! Interior-edge pressure-jump term of eq. (4), assembled to the
            !! nodes as jumpX/jumpY. The CG hat functions of the edge's two
            !! nodes, evaluated at the Gauss points and multiplied by the normal,
            !! depend only on the mesh, so they are computed once (first call)
            !! and saved per interior edge. The per-step arithmetic is in the
            !! same order as before, so the result is bitwise unchanged.

!.....Use appropriate modules

            use mesh, only: AREAS, dp, NM
            use DG, only : ze, wdflg, jumpX, jumpY, wegp
            implicit none

            integer, intent(in) :: IRK
      !! Current RK stage

            real(sz) :: ze_ex, ze_in, nx, ny
            integer :: el_in, el_ex
            integer :: n1, n2
            integer :: L, LED_IN, LED_EX, GED, GP_IN, GP_EX, k, i
            real(sz) :: phi1(3), phi2(3)
            real(sz) :: phi1_edge, phi2_edge, jump1x, jump1y, jump2x, jump2y, jump
            integer :: n1_loc, n2_loc, nm1, nm2, nm3
            ! Saved per interior edge L and Gauss point I: phi_n1(x_I)*NX,
            ! phi_n2(x_I)*NX, phi_n1(x_I)*NY, phi_n2(x_I)*NY
            real(sz), allocatable, save :: c1x(:, :), c2x(:, :), c1y(:, :), c2y(:, :)

            if (allocated(c1x)) then
               if (size(c1x, 2) /= NIEDS) deallocate (c1x, c2x, c1y, c2y)
            end if
            if (.not. allocated(c1x)) then
               allocate (c1x(3, NIEDS), c2x(3, NIEDS), c1y(3, NIEDS), c2y(3, NIEDS))
               do L = 1, NIEDS
                  GED = NIEDN(L)
                  LED_IN = NEDSD(1, GED)
                  EL_IN = NEDEL(1, GED)
                  NX = COSNX(GED)
                  NY = SINNX(GED)
                  N1 = NEDNO(1, GED)
                  N2 = NEDNO(2, GED)

                  nm1 = nm(el_in, 1)
                  nm2 = nm(el_in, 2)
                  nm3 = nm(el_in, 3)

                  ! find which nodes (1,2,3) are connected to the edge
                  n1_loc = findloc([nm1, nm2, nm3], n1, dim=1)
                  n2_loc = findloc([nm1, nm2, nm3], n2, dim=1)

                  ! construct the CG basis functions for the edge
                  phi1 = 0.d0
                  phi2 = 0.d0
                  phi1(n1_loc) = 1.d0
                  phi2(n2_loc) = 1.d0
                  ! convert to DG modal representation
                  phi1 = dg_basis(phi1)
                  phi2 = dg_basis(phi2)

                  do I = 1, 3
                     GP_IN = I
                     phi1_edge = 0.d0
                     phi2_edge = 0.d0
                     do K = 1, 3
                        phi1_edge = phi1_edge + phi1(K)*phi_edge(K, gp_in, led_in, pa)
                        phi2_edge = phi2_edge + phi2(K)*phi_edge(K, gp_in, led_in, pa)
                     end do
                     c1x(I, L) = phi1_edge*NX
                     c2x(I, L) = phi2_edge*NX
                     c1y(I, L) = phi1_edge*NY
                     c2y(I, L) = phi2_edge*NY
                  end do
               end do
            end if

            jumpX = 0.d0
            jumpY = 0.d0
            do L = 1, NIEDS

!.......Retrieve the global and local edge number

               GED = NIEDN(L)
               LED_IN = NEDSD(1, GED)
               LED_EX = NEDSD(2, GED)

!.......Retrieve the elements which share the edge

               EL_IN = NEDEL(1, GED)
               EL_EX = NEDEL(2, GED)

!.......Skip edges with a dry element on either side (ADCIRC_DG_JUMPALL=1: keep all)
               if (jump_skip_dry .and. ((wdflg(el_in) == 0) .or. (wdflg(el_ex) == 0))) cycle

               N1 = NEDNO(1, GED)
               N2 = NEDNO(2, GED)

!.....Compute ZE at each edge Gauss quadrature point and the jump

               jump1x = 0.d0
               jump2x = 0.d0
               jump1y = 0.d0
               jump2y = 0.d0

               quad: do I = 1, 3

                  GP_IN = I
                  GP_EX = NEGP(pa) - I + 1

                  ZE_IN = 0d0
                  ZE_EX = 0d0
                  do K = 1, 3
                     ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                     ZE_EX = ZE_EX + ZE(K, EL_EX, IRK)*PHI_EDGE(K, GP_EX, LED_EX, pa)
                  end do

                  jump = ze_in - ze_ex

                  jump1x = jump1x + c1x(I, L)*jump*wegp(I, 1)
                  jump2x = jump2x + c2x(I, L)*jump*wegp(I, 1)
                  jump1y = jump1y + c1y(I, L)*jump*wegp(I, 1)
                  jump2y = jump2y + c2y(I, L)*jump*wegp(I, 1)

               end do quad

               ! add the jump terms to the two nodes of this edge
               jumpX(n1) = jumpX(n1) + jump1x*XLEN(GED)/2.d0
               jumpX(n2) = jumpX(n2) + jump2x*XLEN(GED)/2.d0
               jumpY(n1) = jumpY(n1) + jump1Y*XLEN(GED)/2.d0
               jumpY(n2) = jumpY(n2) + jump2Y*XLEN(GED)/2.d0

            end do

         end subroutine jump_EDGE_HYDRO

         subroutine INTERNAL_EDGE_HYDRO(IRK)
!! Interior edge integrals <F_hat.n, v> for the DG continuity equation, in two
!! passes over the edges with at least one wet neighbour (wlist, ascending).
!! Pass 1 computes the numerical flux at every Gauss point into fhat(gp, m),
!! writing only slot m (independent iterations; see the p = 1 note). Pass 2 is
!! the original scalar loop in the original edge order: mass-violation check,
!! dry-donor rule, mass-balance flux and the scatter into RHS_ZE of both
!! elements. The summation order of RHS_ZE is unchanged, so results match the
!! original one-pass loop bitwise.

!.....Use appropriate modules

            use mesh, only: AREAS, dp, NM
            use DG, only : ze, wdflg, fluxtype
            use global, only : IMAP_EL_LG, NODES_LG
            implicit none

            integer, intent(in) :: IRK
      !! Current RK stage

            real(sz) :: ze_ex, hb_ex, sfac_ex, ze_in
            real(sz) :: sfac_in, hb_in, nx, ny
            integer :: el_in, el_ex
            integer :: n1, n2
            real(sz) :: U_EDGE, V_EDGE, f_hat
            integer :: L, LED_IN, LED_EX, GED, GP_IN, GP_EX, k, i, ngp
            real(SZ) :: W_IN, W_EX
            real(SZ) :: EDFAC_IN, EDFAC_EX
            real(SZ) :: MASS_EL_IN, MASS_EL_EX
            real(sz) :: z1i, z2i, z3i, z1e, z2e, z3e, u1, u2, u3, v1, v2, v3
            real(sz) :: JUMP, HT_IN, HT_EX, QX_IN, QY_IN, QX_EX, QY_EX, F1_NL
            real(sz) :: FX1_IN, FY1_IN, FX1_EX, FY1_EX, F1_AVG, UN, C_IN, C_EX, EIGMAX
            integer :: M, NW, J
            real(sz), allocatable, save :: fhat(:, :)
      !! Numerical flux F_hat.n at Gauss point gp of the m-th listed edge (pass 1)
            integer, allocatable, save :: wlist(:)
      !! Interior edges (index L into NIEDN) with at least one wet neighbour
            integer, allocatable, save :: eix(:, :)
      !! Static edge data in edge order L: EL_IN, EL_EX, LED_IN, LED_EX, N1, N2
            real(sz), allocatable, save :: c_el(:), s_ed(:)
      !! ADCIRC_DG_FLUX=llf_elem: per-element wave speed bound c_K (per stage) and
      !! static per-edge geometric factor s_e (see flux_mode)
            real(sz) :: cedge, hv, hvmax
            real(sz), allocatable, save :: edr(:, :)
      !! Static edge data in edge order L: NX, NY, HB_IN(gp 1:3), SFAC_IN(gp 1:3),
      !! SFAC_EX(gp 1:3, i.e. exterior points 3:1), XLEN, XLEN/AREAS(EL_IN),
      !! XLEN/AREAS(EL_EX)

            if (.not. allocated(fhat)) allocate (fhat(3, NIEDS), wlist(NIEDS))
            ngp = NEGP(pa)
            if (.not. allocated(eix)) then
               allocate (eix(6, NIEDS), edr(14, NIEDS))
               do L = 1, NIEDS
                  GED = NIEDN(L)
                  EL_IN = NEDEL(1, GED)
                  EL_EX = NEDEL(2, GED)
                  LED_IN = NEDSD(1, GED)
                  LED_EX = NEDSD(2, GED)
                  eix(:, L) = [EL_IN, EL_EX, LED_IN, LED_EX, NEDNO(1, GED), NEDNO(2, GED)]
                  edr(1, L) = COSNX(GED)
                  edr(2, L) = SINNX(GED)
                  do I = 1, min(3, ngp)
                     edr(2 + I, L) = BATHED(I, LED_IN, EL_IN, pa)
                     edr(5 + I, L) = SFACED(I, LED_IN, EL_IN, pa)
                     edr(8 + I, L) = SFACED(ngp - I + 1, LED_EX, EL_EX, pa)
                  end do
                  edr(12, L) = XLEN(GED)
                  edr(13, L) = XLEN(GED)/AREAS(EL_IN)
                  edr(14, L) = XLEN(GED)/AREAS(EL_EX)
               end do
            end if
            if (flux_mode == 1) then
               if (.not. allocated(c_el)) then
                  allocate (c_el(MNE), s_ed(NIEDS))
                  do L = 1, NIEDS
                     hvmax = 0.d0
                     do I = 1, 3
                        hvmax = max(hvmax, edr(2, L)**2 + (edr(1, L)*edr(5 + I, L))**2, &
                                    edr(2, L)**2 + (edr(1, L)*edr(8 + I, L))**2)
                     end do
                     s_ed(L) = sqrt(hvmax)
                  end do
               end if
               ! Largest depth over each element is at a vertex (depth is linear)
               do J = 1, MNE
                  hvmax = 0.d0
                  do I = 1, 3
                     hv = 0.d0
                     do K = 1, 3
                        hv = hv + PHI_CORNER(K, I, 1)*(ZE(K, J, IRK)*NLEQ + HB(K, J, 1))
                     end do
                     hvmax = max(hvmax, hv)
                  end do
                  c_el(J) = sqrt(G*hvmax)
               end do
            end if

!.....Edges with at least one wet neighbour; edges with both sides dry are skipped

            NW = 0
            do L = 1, NIEDS
               GED = NIEDN(L)
               if ((WDFLG(NEDEL(1, GED)) == 1) .or. (WDFLG(NEDEL(2, GED)) == 1)) then
                  NW = NW + 1
                  wlist(NW) = L
               end if
            end do

!.....Pass 1: numerical fluxes. Velocity is taken from EL_IN on both sides
!.....and the exterior bathymetry equals the interior one (HB_EX = HB_IN).

            if (fluxtype == 2 .and. DOFH == 3 .and. ngp == 3) then
               ! p = 1 with the LLF flux: Gauss-point and mode loops unrolled and
               ! llf_flux inlined (same operations in the same order). This is
               ! straight-line code that GCC 13 can vectorize over edges with
               ! !$omp simd and -fopenmp-simd, but on Haswell AVX2 that was ~8%
               ! slower than the scalar loop (the element gathers dominate), so
               ! no simd directive here. Unrolled scalar: -33% vs the original.
               do M = 1, NW
                  L = wlist(M)
                  EL_IN = eix(1, L)
                  EL_EX = eix(2, L)
                  LED_IN = eix(3, L)
                  LED_EX = eix(4, L)
                  NX = edr(1, L)
                  NY = edr(2, L)
                  z1i = ZE(1, EL_IN, IRK); z2i = ZE(2, EL_IN, IRK); z3i = ZE(3, EL_IN, IRK)
                  z1e = ZE(1, EL_EX, IRK); z2e = ZE(2, EL_EX, IRK); z3e = ZE(3, EL_EX, IRK)
                  u1 = U_modal(1, EL_IN); u2 = U_modal(2, EL_IN); u3 = U_modal(3, EL_IN)
                  v1 = V_modal(1, EL_IN); v2 = V_modal(2, EL_IN); v3 = V_modal(3, EL_IN)
                  cedge = 0.d0
                  if (flux_mode == 1) cedge = s_ed(L)*max(c_el(EL_IN), c_el(EL_EX))
                  ! Gauss point 1 (exterior point 3)
                  HB_IN = edr(3, L)
                  SFAC_IN = edr(6, L)
                  SFAC_EX = edr(9, L)
                  U_EDGE = 0d0 + u1*PHI_EDGE(1, 1, LED_IN, pa)
                  U_EDGE = U_EDGE + u2*PHI_EDGE(2, 1, LED_IN, pa)
                  U_EDGE = U_EDGE + u3*PHI_EDGE(3, 1, LED_IN, pa)
                  V_EDGE = 0d0 + v1*PHI_EDGE(1, 1, LED_IN, pa)
                  V_EDGE = V_EDGE + v2*PHI_EDGE(2, 1, LED_IN, pa)
                  V_EDGE = V_EDGE + v3*PHI_EDGE(3, 1, LED_IN, pa)
                  ZE_IN = 0d0 + z1i*PHI_EDGE(1, 1, LED_IN, pa)
                  ZE_IN = ZE_IN + z2i*PHI_EDGE(2, 1, LED_IN, pa)
                  ZE_IN = ZE_IN + z3i*PHI_EDGE(3, 1, LED_IN, pa)
                  ZE_EX = 0d0 + z1e*PHI_EDGE(1, 3, LED_EX, pa)
                  ZE_EX = ZE_EX + z2e*PHI_EDGE(2, 3, LED_EX, pa)
                  ZE_EX = ZE_EX + z3e*PHI_EDGE(3, 3, LED_EX, pa)
                  ! llf_flux(ZE_IN, ZE_EX, HB_IN, HB_IN, U_EDGE, V_EDGE, U_EDGE, V_EDGE, NX, NY, SFAC_IN, SFAC_EX)
                  JUMP = ZE_EX - ZE_IN
                  HT_IN = ZE_IN*NLEQ + HB_IN
                  HT_EX = ZE_EX*NLEQ + HB_IN
                  QX_IN = HT_IN*U_EDGE*NLEQ + U_EDGE*LEQ
                  QY_IN = HT_IN*V_EDGE*NLEQ + V_EDGE*LEQ
                  QX_EX = HT_EX*U_EDGE*NLEQ + U_EDGE*LEQ
                  QY_EX = HT_EX*V_EDGE*NLEQ + V_EDGE*LEQ
                  F1_NL = NLEQ + LEQ*HB_IN
                  FX1_IN = QX_IN*F1_NL*SFAC_IN
                  FY1_IN = QY_IN*F1_NL
                  FX1_EX = QX_EX*F1_NL*SFAC_EX
                  FY1_EX = QY_EX*F1_NL
                  F1_AVG = 0.5d0*((FX1_IN + FX1_EX)*NX + (FY1_IN + FY1_EX)*NY)
                  UN = (U_EDGE*NX + V_EDGE*NY)*NLEQ
                  if (flux_mode == 0) then
                     C_IN = sqrt(G*HT_IN*(NY**2 + (NX*SFAC_IN)**2))
                     C_EX = sqrt(G*HT_EX*(NY**2 + (NX*SFAC_EX)**2))
                     EIGMAX = max(abs(UN + C_IN), abs(UN), abs(UN - C_IN), &
                                  abs(UN + C_EX), abs(UN), abs(UN - C_EX))
                  else
                     EIGMAX = abs(UN) + cedge
                  end if
                  fhat(1, M) = F1_AVG - 0.5d0*EIGMAX*(JUMP)
                  ! Gauss point 2 (exterior point 2)
                  HB_IN = edr(4, L)
                  SFAC_IN = edr(7, L)
                  SFAC_EX = edr(10, L)
                  U_EDGE = 0d0 + u1*PHI_EDGE(1, 2, LED_IN, pa)
                  U_EDGE = U_EDGE + u2*PHI_EDGE(2, 2, LED_IN, pa)
                  U_EDGE = U_EDGE + u3*PHI_EDGE(3, 2, LED_IN, pa)
                  V_EDGE = 0d0 + v1*PHI_EDGE(1, 2, LED_IN, pa)
                  V_EDGE = V_EDGE + v2*PHI_EDGE(2, 2, LED_IN, pa)
                  V_EDGE = V_EDGE + v3*PHI_EDGE(3, 2, LED_IN, pa)
                  ZE_IN = 0d0 + z1i*PHI_EDGE(1, 2, LED_IN, pa)
                  ZE_IN = ZE_IN + z2i*PHI_EDGE(2, 2, LED_IN, pa)
                  ZE_IN = ZE_IN + z3i*PHI_EDGE(3, 2, LED_IN, pa)
                  ZE_EX = 0d0 + z1e*PHI_EDGE(1, 2, LED_EX, pa)
                  ZE_EX = ZE_EX + z2e*PHI_EDGE(2, 2, LED_EX, pa)
                  ZE_EX = ZE_EX + z3e*PHI_EDGE(3, 2, LED_EX, pa)
                  ! llf_flux(ZE_IN, ZE_EX, HB_IN, HB_IN, U_EDGE, V_EDGE, U_EDGE, V_EDGE, NX, NY, SFAC_IN, SFAC_EX)
                  JUMP = ZE_EX - ZE_IN
                  HT_IN = ZE_IN*NLEQ + HB_IN
                  HT_EX = ZE_EX*NLEQ + HB_IN
                  QX_IN = HT_IN*U_EDGE*NLEQ + U_EDGE*LEQ
                  QY_IN = HT_IN*V_EDGE*NLEQ + V_EDGE*LEQ
                  QX_EX = HT_EX*U_EDGE*NLEQ + U_EDGE*LEQ
                  QY_EX = HT_EX*V_EDGE*NLEQ + V_EDGE*LEQ
                  F1_NL = NLEQ + LEQ*HB_IN
                  FX1_IN = QX_IN*F1_NL*SFAC_IN
                  FY1_IN = QY_IN*F1_NL
                  FX1_EX = QX_EX*F1_NL*SFAC_EX
                  FY1_EX = QY_EX*F1_NL
                  F1_AVG = 0.5d0*((FX1_IN + FX1_EX)*NX + (FY1_IN + FY1_EX)*NY)
                  UN = (U_EDGE*NX + V_EDGE*NY)*NLEQ
                  if (flux_mode == 0) then
                     C_IN = sqrt(G*HT_IN*(NY**2 + (NX*SFAC_IN)**2))
                     C_EX = sqrt(G*HT_EX*(NY**2 + (NX*SFAC_EX)**2))
                     EIGMAX = max(abs(UN + C_IN), abs(UN), abs(UN - C_IN), &
                                  abs(UN + C_EX), abs(UN), abs(UN - C_EX))
                  else
                     EIGMAX = abs(UN) + cedge
                  end if
                  fhat(2, M) = F1_AVG - 0.5d0*EIGMAX*(JUMP)
                  ! Gauss point 3 (exterior point 1)
                  HB_IN = edr(5, L)
                  SFAC_IN = edr(8, L)
                  SFAC_EX = edr(11, L)
                  U_EDGE = 0d0 + u1*PHI_EDGE(1, 3, LED_IN, pa)
                  U_EDGE = U_EDGE + u2*PHI_EDGE(2, 3, LED_IN, pa)
                  U_EDGE = U_EDGE + u3*PHI_EDGE(3, 3, LED_IN, pa)
                  V_EDGE = 0d0 + v1*PHI_EDGE(1, 3, LED_IN, pa)
                  V_EDGE = V_EDGE + v2*PHI_EDGE(2, 3, LED_IN, pa)
                  V_EDGE = V_EDGE + v3*PHI_EDGE(3, 3, LED_IN, pa)
                  ZE_IN = 0d0 + z1i*PHI_EDGE(1, 3, LED_IN, pa)
                  ZE_IN = ZE_IN + z2i*PHI_EDGE(2, 3, LED_IN, pa)
                  ZE_IN = ZE_IN + z3i*PHI_EDGE(3, 3, LED_IN, pa)
                  ZE_EX = 0d0 + z1e*PHI_EDGE(1, 1, LED_EX, pa)
                  ZE_EX = ZE_EX + z2e*PHI_EDGE(2, 1, LED_EX, pa)
                  ZE_EX = ZE_EX + z3e*PHI_EDGE(3, 1, LED_EX, pa)
                  ! llf_flux(ZE_IN, ZE_EX, HB_IN, HB_IN, U_EDGE, V_EDGE, U_EDGE, V_EDGE, NX, NY, SFAC_IN, SFAC_EX)
                  JUMP = ZE_EX - ZE_IN
                  HT_IN = ZE_IN*NLEQ + HB_IN
                  HT_EX = ZE_EX*NLEQ + HB_IN
                  QX_IN = HT_IN*U_EDGE*NLEQ + U_EDGE*LEQ
                  QY_IN = HT_IN*V_EDGE*NLEQ + V_EDGE*LEQ
                  QX_EX = HT_EX*U_EDGE*NLEQ + U_EDGE*LEQ
                  QY_EX = HT_EX*V_EDGE*NLEQ + V_EDGE*LEQ
                  F1_NL = NLEQ + LEQ*HB_IN
                  FX1_IN = QX_IN*F1_NL*SFAC_IN
                  FY1_IN = QY_IN*F1_NL
                  FX1_EX = QX_EX*F1_NL*SFAC_EX
                  FY1_EX = QY_EX*F1_NL
                  F1_AVG = 0.5d0*((FX1_IN + FX1_EX)*NX + (FY1_IN + FY1_EX)*NY)
                  UN = (U_EDGE*NX + V_EDGE*NY)*NLEQ
                  if (flux_mode == 0) then
                     C_IN = sqrt(G*HT_IN*(NY**2 + (NX*SFAC_IN)**2))
                     C_EX = sqrt(G*HT_EX*(NY**2 + (NX*SFAC_EX)**2))
                     EIGMAX = max(abs(UN + C_IN), abs(UN), abs(UN - C_IN), &
                                  abs(UN + C_EX), abs(UN), abs(UN - C_EX))
                  else
                     EIGMAX = abs(UN) + cedge
                  end if
                  fhat(3, M) = F1_AVG - 0.5d0*EIGMAX*(JUMP)
               end do
            else
               do M = 1, NW
                  L = wlist(M)
                  GED = NIEDN(L)
                  EL_IN = NEDEL(1, GED)
                  EL_EX = NEDEL(2, GED)
                  LED_IN = NEDSD(1, GED)
                  LED_EX = NEDSD(2, GED)
                  NX = COSNX(GED)
                  NY = SINNX(GED)
                  do I = 1, 3
                     GP_IN = I
                     GP_EX = ngp - I + 1
                     HB_IN = BATHED(GP_IN, LED_IN, EL_IN, pa)
                     SFAC_IN = SFACED(GP_IN, LED_IN, EL_IN, pa)
                     SFAC_EX = SFACED(GP_EX, LED_EX, EL_EX, pa)
                     ZE_IN = 0d0
                     ZE_EX = 0d0
                     U_EDGE = 0d0
                     V_EDGE = 0d0
                     do K = 1, 3
                        U_EDGE = U_EDGE + U_modal(K, EL_IN)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                        V_EDGE = V_EDGE + V_modal(K, EL_IN)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                        ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                        ZE_EX = ZE_EX + ZE(K, EL_EX, IRK)*PHI_EDGE(K, GP_EX, LED_EX, pa)
                     end do
                     fhat(I, M) = numerical_flux(ZE_IN, ZE_EX, HB_IN, HB_IN, U_EDGE, V_EDGE, &
                                                 U_EDGE, V_EDGE, NX, NY, SFAC_IN, SFAC_EX)
                  end do
               end do
            end if

!.....Pass 2: wet/dry rules and scatter, in the original order

            do M = 1, NW

               L = wlist(M)
               GED = NIEDN(L)
               EL_IN = eix(1, L)
               EL_EX = eix(2, L)
               LED_IN = eix(3, L)
               LED_EX = eix(4, L)

!.....Total mass in the elements (for the mass-violation check)

               MASS_EL_IN = (ZE(1, EL_IN, IRK) + HB(1, EL_IN, 1))*AREAS(EL_IN)*0.5d0
               MASS_EL_EX = (ZE(1, EL_EX, IRK) + HB(1, EL_EX, 1))*AREAS(EL_EX)*0.5d0

               N1 = eix(5, L)
               N2 = eix(6, L)

               EDFAC_IN = edr(13, L)
               EDFAC_EX = edr(14, L)

               do I = 1, 3

                  GP_IN = I
                  GP_EX = ngp - I + 1
                  F_HAT = fhat(I, M)

!.....Check if the flux is large enough to dry up the elements
!.....1.01D0 is a safty factor.

                  ! With stage_check, stage_mean_depth_check replaces this heuristic
                  if (.not. stage_check .and. ((1.01d0*F_HAT*edr(12, L)*DTDP >= MASS_EL_IN) &
                      .or. (1.01d0*F_HAT*edr(12, L)*DTDP*(-1.d0) >= &
                            MASS_EL_EX))) then
#if 1
                    ! Gauss-point states for the message (pass 1 does not keep them)
                    HB_IN = BATHED(GP_IN, LED_IN, EL_IN, pa)
                    ZE_IN = 0d0
                    ZE_EX = 0d0
                    U_EDGE = 0d0
                    V_EDGE = 0d0
                    do K = 1, 3
                       U_EDGE = U_EDGE + U_modal(K, EL_IN)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                       V_EDGE = V_EDGE + V_modal(K, EL_IN)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                       ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                       ZE_EX = ZE_EX + ZE(K, EL_EX, IRK)*PHI_EDGE(K, GP_EX, LED_EX, pa)
                    end do
                    print '(a,i6,a,es14.6,a,i9)', 'ERROR: Mass violation on proc ', MYPROC, &
                       '  t=', dg_time, '  local edge ', ged
#ifdef CMPI
                    print '(a,2i10,a,2i10)', '  el_in/el_ex (local)', el_in, el_ex, &
                       '  (global)', abs(IMAP_EL_LG(el_in)), abs(IMAP_EL_LG(el_ex))
                    print '(a,2i10)', '  edge nodes (global)', abs(NODES_LG(N1)), abs(NODES_LG(N2))
#else
                    print '(a,2i10,a,2i10)', '  el_in/el_ex', el_in, el_ex, '  edge nodes', N1, N2
#endif
                    print '(a,2i2,a,2es12.4,a,es12.4,a,i2)', '  wdflg', wdflg(el_in), wdflg(el_ex), &
                       '  mass', MASS_EL_IN, MASS_EL_EX, '  F_hat*len*dt', F_HAT*XLEN(GED)*DTDP, '  gp', I
                    print '(a,3f12.5,a,3es12.4)', '  ze_in/ze_ex/hb at gp', ZE_IN, ZE_EX, HB_IN, &
                       '  u,v,|e|', U_EDGE, V_EDGE, XLEN(GED)
                    print '(a,2es12.4,a,2f12.5)', '  areas in/ex', AREAS(EL_IN), AREAS(EL_EX), &
                       '  mean H in/ex', ZE(1, EL_IN, IRK) + HB(1, EL_IN, 1), ZE(1, EL_EX, IRK) + HB(1, EL_EX, 1)
                    flush (6)
#ifdef CMPI
                    call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
                    stop
#endif
#else
                           !uu1(n1) = 0.d0
                           !uu1(n2) = 0.d0
                           !vv1(n1) = 0.d0
                           !vv1(n2) = 0.d0
                  if (1.01d0*F_HAT*XLEN(GED)*DTDP >= MASS_EL_IN) then
                    noff(el_in) = 0
                   else
                     noff(el_ex) = 0
                   endif
                     cycle
#endif
                  end if

!........Check to make sure mass flux is not coming from a dry element
                     if (wdflg(el_in) == 0) then
! el_in is dry !
                        if (f_hat > 0) then
! flux going from the dry element (in)
! skip flux
                           ! uu1(n1) = 0.d0
                           ! uu1(n2) = 0.d0
                           ! vv1(n1) = 0.d0
                           ! vv1(n2) = 0.d0
                          ! U_T = uu2(n1)*TX + vv2(n1)*TY
                          ! uu1(n1) = U_T*TX
                          ! vv1(n1) = U_T*TY
                          ! U_T = uu2(n2)*TX + vv2(n2)*TY
                          ! uu1(n2) = U_T*TX
                          ! vv1(n2) = U_T*TY
                          !call projectMomentum()
                           cycle
                        end if

                     elseif (wdflg(el_ex) == 0) then

! el_ex is dry
                        if (f_hat < 0) then
! flux comming from dry size (ex)
! skip flux
                           ! uu1(n1) = 0.d0
                           ! uu1(n2) = 0.d0
                           ! vv1(n1) = 0.d0
                           ! vv1(n2) = 0.d0
                          ! U_T = uu1(n1)*TX + vv1(n1)*TY
                          ! uu1(n1) = U_T*TX
                          ! vv1(n1) = U_T*TY
                          ! U_T = uu1(n2)*TX + vv1(n2)*TY
                          ! uu1(n2) = U_T*TX
                          ! vv1(n2) = U_T*TY
                          !call projectMomentum()
                           cycle
                        end if
                     end if
                  if (mb_on) mb_edge_flux(GED) = mb_edge_flux(GED) + 0.5d0*edr(12, L)*WEGP(I, pa)*F_HAT
                  do K = 1, 3

                     W_IN = EDFAC_IN*EDGEQ(K, GP_IN, LED_IN, pa)
                     W_EX = EDFAC_EX*EDGEQ(K, GP_EX, LED_EX, pa)

                     RHS_ZE(K, EL_IN, IRK) = RHS_ZE(K, EL_IN, IRK) - W_IN*F_HAT
                     RHS_ZE(K, EL_EX, IRK) = RHS_ZE(K, EL_EX, IRK) + W_EX*F_HAT
                  end do
               end do
            end do

         end subroutine INTERNAL_EDGE_HYDRO

         subroutine RHS_DG_HYDRO(IRK)
!! This subroutine computes the area integrals for the DG hydro and
!! adds them into the RHS. For each element E, these terms appear as
!! $$(\nabla v, F)_{E} - \langle \hat{F}_n, v \rangle_{\partial E}$$

            use GLOBAL, only: dtdp, eta2, uu1, vv1
            use mesh, only : NM
            use mod_sizes, only: MNE
            use dg_precipitation, only: elem_rain

            implicit none

            integer, intent(in) :: IRK

            integer :: L, k, i
            real(SZ) :: source_r
            real(SZ) :: DEPTH, F1_NL
            real(SZ) :: DTDPH, SFACQUAD

            real(sz) :: ze_in, hb_in, dhb_x, dhb_y
            real(sz) :: fx_in, fy_in
            real(sz) :: u_quad, v_quad

            DTDPH = 1.d0/DTDP

!$omp simd
            do L = 1, MNE

!.......namo - rain source before wet/dry check

               source_r = elem_rain(L)
               do K = 1, 3
                  do I = 1, 3
                     RHS_ZE(K, L, IRK) = RHS_ZE(K, L, IRK) + SRFAC(K, I, L, pa)*SOURCE_R
                  end do
               end do

!.......If element is dry then skip calculations

               wet: if (WDFLG(L) == 1) then

!.......Compute ZE, QX, QY, and HB at each area Gauss quadrature point

                  do I = 1, 3

                     U_QUAD = 0d0
                     V_QUAD = 0d0

                     ZE_IN = 0d0
                     HB_IN = BATH(I, L, pa)
                     DHB_X = DBATHDX(I, L, pa)
                     DHB_Y = DBATHDY(I, L, pa)

                     SFACQUAD = SFAC_ELEM(I, L, pa)

                     do K = 1, 3
                        U_QUAD = U_QUAD + U_modal(K, L)*PHI_AREA(K, I, pa)
                        V_QUAD = V_QUAD + V_modal(K, L)*PHI_AREA(K, I, pa)
                        ZE_IN = ZE_IN + ZE(K, L, IRK)*PHI_AREA(K, I, pa)

                     end do

                     DEPTH = ZE_IN + HB_IN

!.........Compute continuity fluxes

                     F1_NL = NLEQ + LEQ*HB_IN

!FX_IN = QX_IN*F1_NL*SFACQUAD
                     FX_IN = U_QUAD*HB_IN*SFACQUAD*LEQ + U_QUAD*DEPTH*SFACQUAD*NLEQ
!     for linear swe
                     FY_IN = V_QUAD*HB_IN*LEQ + V_QUAD*DEPTH*NLEQ

                     do K = 2, 3

                        RHS_ZE(K, L, IRK) = RHS_ZE(K, L, IRK) + XFAC(K, I, L, pa)*FX_IN &
                                            + YFAC(K, I, L, pa)*FY_IN
                     end do
                  end do
               end if wet
            end do

            return
         end subroutine RHS_DG_HYDRO

         subroutine ocean_edge_hydro(irk, timedg, rampdg)

! adcirc new stuff
            use boundaries, only: nope
            use mesh, only: areas
            use GLOBAL, only: NBFR, PER, AMIG, FF, H0, IFNLFA, FACE, ETA2

            implicit none

      !! Current RK stage
            integer, intent(in) :: irk
            real(sz), intent(in) :: timedg, rampdg

!.....Declare local variables

            real(sz) :: u_edge, v_edge, nx, ny, ze_in, ze_ex, hb_in, hb_ex
            real(sz) :: f_hat, sfac_ex, sfac_in, w_in
            integer ::  el_in, n1, n2

            integer :: L, LED, GED, i, k, jj
            integer:: IPT
            real(SZ):: ZEFREQ
            real(SZ), dimension(2):: EFA_GPT, EMO_GPT, ARG_GPT, ZE_GPT
            integer :: ncyc
            real(sz) :: argj, rff

            do L = 1, needs

!.....Retrieve the global and local edge number

               GED = NEEDN(L)
               LED = NEDSD(1, GED)

!.....Retrieve the elements which share the edge

               EL_IN = NEDEL(1, GED)

!.....If the element is dry then skip the edge calculation

               wet: if (WDFLG(EL_IN) == 1) then

!.....Retrieve the components of the normal vector to the edge

                  NX = COSNX(GED)
                  NY = SINNX(GED)

!.....Retrieve the nodes of the edge

                  N1 = NEDNO(1, GED)
                  N2 = NEDNO(2, GED)

!.....Compute ZE, QX, QY, and HB at each edge Gauss quadrature point

                  do I = 1, 3
                     ZE_EX = 0.d0

                     HB_IN = BATHED(I, LED, EL_IN, pa)
                     SFAC_IN = SFACED(I, LED, EL_IN, pa)

!.....Compute the specified open ocean elevation

                     do JJ = 1, NBFR

                        if (abs(PER(JJ)) <= 1d-15) then
                           NCYC = 0
                        else
                           NCYC = int(TIMEDG/PER(JJ))
                        end if

!...........Surface Elevation

                        ARGJ = AMIG(JJ)*(TIMEDG - real(NCYC, 8)*PER(JJ)) + FACE(JJ)
                        RFF = FF(JJ)*RAMPDG

!..............linearly interpolate from the time-series of the harmonic forcing
                        do IPT = 1, 2
                           EFA_GPT(IPT) = EFA_DG(JJ, L, IPT); 
                           EMO_GPT(IPT) = EMO_DG(JJ, L, IPT); 
                           ARG_GPT(IPT) = ARGJ - EFA_GPT(IPT); 
                           ZE_GPT(IPT) = EMO_GPT(IPT)*RFF*cos(ARG_GPT(IPT)); 
                        end do

                        ZEFREQ = 0.5d0*(ZE_GPT(1) + ZE_GPT(2)) + &
                                 0.5d0*(ZE_GPT(2) - ZE_GPT(1))*XEGP(I, pa); 
                        ZE_EX = ZE_EX + ZEFREQ; 
                     end do

!.....For non-periodic elevation bcs

                     if ((NBFR == 0) .and. (NOPE > 0)) then
                        ZE_EX = 0.5d0*(ETA2(N1) + ETA2(N2)) &
                                + 0.5d0*(ETA2(N2) - ETA2(N1))*XEGP(I, pa)
                     end if

!.....Compute the solution at the interior state

                     ZE_IN = 0d0
                     U_EDGE = 0d0
                     V_EDGE = 0d0
                     do K = 1, 3

                        U_EDGE = U_EDGE + U_modal(K, EL_IN)*PHI_EDGE(K, I, LED, pa)
                        V_EDGE = V_EDGE + V_modal(K, EL_IN)*PHI_EDGE(K, I, LED, pa)
                        ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, I, LED, pa)

                     end do

!.....Set the exterior value of the bathymetry equal to the interior

                     HB_EX = HB_IN
                     SFAC_EX = SFAC_IN

                     IF (LoadGeoidOffset) then
                        ZE_EX = ZE_EX + .5*(GeoidOffset(N1)+GeoidOffset(N2))
                     endif

                     ! Eirik's fix
                     if ((ZE_EX*real(IFNLFA, 8) + HB_EX) <= 0.d0) then
                        ZE_EX = abs(HB_EX) + H0
                     end if
!DIR$ FORCEINLINE
                     F_hat = numerical_flux(ZE_IN, ZE_EX, HB_IN, HB_EX, U_EDGE, V_EDGE, &
                                      U_EDGE, V_EDGE, NX, NY, SFAC_IN, SFAC_EX)
                     if (mb_on) mb_edge_flux(GED) = mb_edge_flux(GED) + 0.5d0*XLEN(GED)*WEGP(I, pa)*F_HAT

!.....Compute the edge integral
                     do K = 1, 3

                        W_IN = 2.0d0*M_INV(K, pa)/AREAS(EL_IN)*XLEN(GED)* &
                               PHI_EDGE(K, I, LED, pa)*WEGP(I, pa)

                        RHS_ZE(K, EL_IN, IRK) = RHS_ZE(K, EL_IN, IRK) - W_IN*F_HAT

                     end do
                  end do

               end if wet
            end do

         end subroutine ocean_edge_hydro

!
!     SUBROUTINE:  WRITE_RESULTS
!
!     Taken from the timestep subroutine.  Modified to include
!     interpolation of DG modal degrees of freedom to the nodes.  These
!     multiple nodal values are then averaged to a single value.
!
!     Aug ??, 2005, sb, Modifications for parallel runs
!     Jan 01, 2007, sb, Files are forced to be written if FORCE_WRITE = .TRUE.
!
!***********************************************************************

         subroutine WRITE_RESULTS()

!.....Use appropriate modules

            use GLOBAL, only: eta2, h0
            use MESH, only: NM, AREAS, dp
            use mod_sizes, only: MNP
            use dg, only : el_count, eletab, ze, hb

            integer ::   kk, i, n1, n2, n3, no_nbors, nbor_el, k, j
            real(sz) ::  ze1, ze2, ze3, ze_dg, area_sum, area, depth
            real(sz) :: node_area(MNP), node_ze(MNP), hb_dg
!.....Transform from modal coordinates to nodal coordinates and average
!.....to single nodal values
            node_area = 0.d0
            node_ze = 0.d0
            do I = 1, MNE
               if (NOFF(I) == 1) then
                  N1 = NM(I, 1)
                  N2 = NM(I, 2)
                  N3 = NM(I, 3)

                  node_area(n1) = node_area(n1) + 0.5d0*areas(I)
                  node_area(n2) = node_area(n2) + 0.5d0*areas(I)
                  node_area(n3) = node_area(n3) + 0.5d0*areas(I)

                  ze1 = 0
                  ze2 = 0
                  ze3 = 0
                  do KK = 1, DOFH
                     ZE1 = ZE1 + PHI_CORNER(KK, 1, 1)*ZE(KK, I, 1)
                     ZE2 = ZE2 + PHI_CORNER(KK, 2, 1)*ZE(KK, I, 1)
                     ZE3 = ZE3 + PHI_CORNER(KK, 3, 1)*ZE(KK, I, 1)
                  end do

                  node_ze(N1) = node_ze(n1) + ze1*0.5d0*areas(i)
                  node_ze(N2) = node_ze(n2) + ze2*0.5d0*areas(i)
                  node_ze(N3) = node_ze(n3) + ze3*0.5d0*areas(i)
               end if
            end do

!$omp simd
            do I = 1, MNP
               if ((node_area(i) > 0) ) then
                  ! The wet-element average of linear vertex values can put the
                  ! nodal depth at or below zero next to steep elements. Momentum
                  ! divides wind stress by H = DP + ETA2 and Manning friction
                  ! uses H**(1/3), so keep the nodal depth >= H0 (dry threshold).
                  eta2(i) = max(node_ze(i)/node_area(i), H0 - dp(i))
               else
                  eta2(i) = H0 - dp(i)
                  nodecode(i) = 0
               end if
               if (eta2(i) + dp(i) > h0 + 1e-5) then
                  nodecode(i) = 1
               else
                  nodecode(i) = 0
               endif
            end do
         end subroutine WRITE_RESULTS

         subroutine projectMomentum()
!! Convert nodal `UU2`,`VV2` into DG modal representation
!!`U_modal`, `V_modal`

            use global, only: UU2, VV2, nodecode
            use mesh, only: NM
            use mod_sizes, only: MNE
            implicit none

            integer :: N1, N2, N3, J
            real(8) :: u1, u2, u3, v1, v2, v3

            do J = 1, MNE
               N1 = NM(J, 1)
               N2 = NM(J, 2)
               N3 = NM(J, 3)

               u1 = UU1(N1)
               u2 = UU1(N2)
               u3 = UU1(N3)

               v1 = VV1(N1)
               v2 = VV1(N2)
               v3 = VV1(N3)

               U_modal(1, J) = (1.d0/3.d0*(u1 + u2 + u3))
               U_modal(2, J) = (-1.d0/6.d0*(u1 + u2) + 1.d0/3.d0*u3)
               U_modal(3, J) = (-0.5d0*u1 + 0.5d0*u2)

               V_modal(1, J) = (1.d0/3.d0*(v1 + v2 + v3))
               V_modal(2, J) = (-1.d0/6.d0*(v1 + v2) + 1.d0/3.d0*v3)
               V_modal(3, J) = (-0.5d0*v1 + 0.5d0*v2)

            end do

! Rearrange loops

         end subroutine projectMomentum

!     SUBROUTINE COMPUTE OCEAN PRESSURE
!--------------------------------------
!     Compute the elevation at the ocean boundary nodes specifically
!     for use in computing the barotropic pressure in the momentum equations.
!     The pressure terms require exact values at the ocean boundary (and
!     not just the weakly enforced DG values).
!--------------------------------------
!     Modifies: ETA2 at the elevation-specified nodes NBD(1:NETA), which
!               are overwritten with the specified elevation at timeh
!******************************************************************************
         subroutine computeOceanPressure(timeh, forceFlag)
            use global, only: PER, FACE, FF, EMO, EFA, rampElev, &
                              nbfr, AMIG, ETA2, ESBIN1, ESBIN2
            use boundaries, only: NETA, NBD, NOPE
            use mesh, only: NM

            real(sz), intent(in) :: timeh
            logical, intent(in) :: forceFlag

            ! Local vars
            integer :: NCYC, NBDI, J, I, n1, n2, n3, L, LED, GED
            real(sz) :: ARG, ARGJ, RFF

!.....If we have fort.19
            if ((NBFR == 0) .and. (NOPE > 0)) then
               do I = 1, NETA
                  NBDI = NBD(I)
                  ETA2(NBDI) = rampdg*(ESBIN1(I) + ETRATIO*(ESBIN2(I) - ESBIN1(I)))
               end do

            else

!.....Else if we use periodic elevation BC

               ! Zero the elevation-specified nodes
               do J = 1, NETA
                  ETA2(NBD(J)) = 0.d0
               end do

               !Compute the elevation-specified values at timeh
               do J = 1, NBFR
                  if (abs(PER(J)) <= 1d-15) then
                     NCYC = 0
                  else
                     NCYC = int(timeh/PER(J))
                  end if
                  ARGJ = AMIG(J)*(timeh - real(NCYC, 8)*PER(J)) + FACE(J)
                  RFF = FF(J)*RampElev
                  do I = 1, NETA
                     ARG = ARGJ - EFA(J, I)
                     NBDI = NBD(I)
                     ETA2(NBDI) = ETA2(NBDI) + EMO(J, I)*RFF*cos(ARG)
                  end do
               end do

            end if
            if (LoadGeoidOffset) then
               do I = 1, NETA
                  ETA2(NBD(I)) = ETA2(NBD(I)) + GeoidOffset(NBD(I))
               end do
            end if

         end subroutine computeOceanPressure


!------------------------------------------------------------------------------
!     Mass-balance diagnostic
!
!     For each element K (A_K = area, zbar = mode-1 coefficient = element mean
!     elevation, Phi_e = integral of F_hat.n over edge e):
!        r_K = A_K*(zbar_K^{n+1} - zbar_K^n) + dt*sum_{e in K} s_{K,e}*Phi_e
!     where s = +1 if K = NEDEL(1,e) (n points out of K) and -1 otherwise.
!     r_K = 0 means each element's mass change equals its single-valued edge
!     fluxes, i.e. local conservation. With rain, the rain volume added to
!     mode 1 in RHS_DG_HYDRO, dt*A_K*sum_i SRFAC(1,i,K)*R_K, is subtracted
!     from r_K and counted as a source. Globally:
!        V(t) - V(0) - (cumulative net boundary inflow) - (cumulative rain) = 0.
!     Valid for forward Euler (NRK = 1). Under MPI, r_K is
!     evaluated for owned elements only (their edge fluxes are all computed
!     locally), boundary inflow is counted on edges of owned elements, and
!     volume, inflow, sum|r_K|, n_wet (sum) and max|r_K|/A_K (max) are reduced.
!------------------------------------------------------------------------------
         subroutine mass_check_init()
            use DG, only: MNED
            use mesh, only: AREAS
            character(len=16) :: envval
            integer :: envlen, envstat, j

            call get_environment_variable('ADCIRC_DG_MASSCHECK', envval, envlen, envstat)
            if (envstat /= 0) return
            if (trim(envval) == '0' .or. envlen == 0) return
            if (NRK /= 1) then
               if (myproc == 0) write (*, *) 'ADCIRC_DG_MASSCHECK ignored: requires NRK = 1'
               return
            end if

            mb_on = .true.
            allocate (mb_edge_flux(MNED), mb_ze_old(MNE), mb_is_bnd(MNED))
            mb_is_bnd = .false.
            mb_is_bnd(NEEDN(1:NEEDS)) = .true.
            mb_is_bnd(NFEDN(1:NFEDS)) = .true.
            mb_vol0 = 0.d0
            do j = 1, MNE
               if (.not. mb_owned(j)) cycle
               mb_vol0 = mb_vol0 + 0.5d0*AREAS(j)*(ZE(1, j, 1) + HB(1, j, 1))
            end do
            call mb_reduce_sum(mb_vol0)
            mb_cum_inflow = 0.d0
            mb_cum_rain = 0.d0
            if (myproc /= 0) return
            open (newunit=mb_unit, file='dg_mass_balance.txt', status='replace', action='write')
            write (mb_unit, '(a)') '# it  time(s)  volume(m3)  dV=V-V0  cum_inflow  global_err=dV-inflow-rain' // &
               '  rel_global_err  max|r_K|/A_K(m)  sum|r_K|(m3)  n_wet  cum_rain(m3)'
         end subroutine mass_check_init

         logical function mb_owned(j)
            !! True if this rank owns element j (always true in serial)
#ifdef CMPI
            use messenger_elem, only: RESELEM
#endif
            integer, intent(in) :: j
#ifdef CMPI
            mb_owned = RESELEM(j)
#else
            mb_owned = j > 0
#endif
         end function mb_owned

         subroutine mb_reduce_sum(x)
            !! Sum a scalar across compute ranks (no-op in serial)
#ifdef CMPI
            use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_DOUBLE_PRECISION, MPI_SUM
            use global, only: comm
            integer :: ierr
#endif
            real(8), intent(inout) :: x
#ifdef CMPI
            call MPI_Allreduce(MPI_IN_PLACE, x, 1, MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
#endif
         end subroutine mb_reduce_sum

         subroutine mb_reduce_max(x)
            !! Max of a scalar across compute ranks (no-op in serial)
#ifdef CMPI
            use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_DOUBLE_PRECISION, MPI_MAX
            use global, only: comm
            integer :: ierr
#endif
            real(8), intent(inout) :: x
#ifdef CMPI
            call MPI_Allreduce(MPI_IN_PLACE, x, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm, ierr)
#endif
         end subroutine mb_reduce_max

         subroutine mass_check_begin()
            mb_edge_flux = 0.d0
            mb_ze_old(1:MNE) = ZE(1, 1:MNE, 1)
         end subroutine mass_check_begin

         subroutine mass_check_end(it, time)
            use mesh, only: AREAS
            use DG, only: NEDGES
            use dg_precipitation, only: elem_rain
            integer, intent(in) :: it
            real(8), intent(in) :: time

            integer :: j, e, k, ged
            real(8) :: area, r, rmax, rsum, vol, inflow, dv, gerr, nwet, rain, dzrain
            real(8), allocatable :: net_out(:)

            allocate (net_out(MNE))
            net_out = 0.d0
            inflow = 0.d0
            do ged = 1, NEDGES
               if (mb_edge_flux(ged) == 0.d0) cycle
               net_out(NEDEL(1, ged)) = net_out(NEDEL(1, ged)) + mb_edge_flux(ged)
               if (mb_is_bnd(ged)) then
                  if (mb_owned(NEDEL(1, ged))) inflow = inflow - mb_edge_flux(ged)
               else
                  net_out(NEDEL(2, ged)) = net_out(NEDEL(2, ged)) - mb_edge_flux(ged)
               end if
            end do
            call mb_reduce_sum(inflow)
            mb_cum_inflow = mb_cum_inflow + DTDP*inflow

            rmax = 0.d0
            rsum = 0.d0
            vol = 0.d0
            nwet = 0.d0
            rain = 0.d0
            do j = 1, MNE
               if (.not. mb_owned(j)) cycle
               if (WDFLG(j) == 1) nwet = nwet + 1.d0
               area = 0.5d0*AREAS(j)
               ! Mode-1 rain increment, as added in RHS_DG_HYDRO
               dzrain = 0.d0
               do k = 1, 3
                  dzrain = dzrain + SRFAC(1, k, j, pa)*elem_rain(j)
               end do
               dzrain = DTDP*dzrain
               rain = rain + area*dzrain
               r = area*(ZE(1, j, 1) - mb_ze_old(j) - dzrain) + DTDP*net_out(j)
               rmax = max(rmax, abs(r)/area)
               rsum = rsum + abs(r)
               vol = vol + area*(ZE(1, j, 1) + HB(1, j, 1))
            end do
            call mb_reduce_sum(vol)
            call mb_reduce_sum(rsum)
            call mb_reduce_sum(nwet)
            call mb_reduce_sum(rain)
            call mb_reduce_max(rmax)
            deallocate (net_out)
            mb_cum_rain = mb_cum_rain + rain
            if (myproc /= 0) return
            dv = vol - mb_vol0
            gerr = dv - mb_cum_inflow - mb_cum_rain
            write (mb_unit, '(i10,1x,es16.8,1x,es22.14,6(1x,es13.5),1x,i9,1x,es13.5)') it, time, vol, dv, &
               mb_cum_inflow, gerr, gerr/mb_vol0, rmax, rsum, nint(nwet), mb_cum_rain
            if (mod(it, 100) == 0) flush (mb_unit)
         end subroutine mass_check_end

         subroutine adjust_depth()
            use global, only: NOFF, nodecode, uu1, vv1
            use global, only: H0
            use mesh, only: NM, DP
            use mod_sizes, only: MNE

            implicit none

           integer :: j, k, kk
           real(sz) :: zevertex(3), depth(3)

           do j = 1,MNE
               zevertex = 0.d0

               do Kk = 1, 3
                  ZEVERTEX(1) = ZEVERTEX(1) + PHI_CORNER(KK, 1, 1)*ZE(kk, j, 1)
                  ZEVERTEX(2) = ZEVERTEX(2) + PHI_CORNER(KK, 2, 1)*ZE(kk, j, 1)
                  ZEVERTEX(3) = ZEVERTEX(3) + PHI_CORNER(KK, 3, 1)*ZE(kk, j, 1)
               end do

               do k = 1, 3
                  depth(k) = zevertex(k) + DP(NM(j, k))
                  if (depth(k) < (H0-1e6)) then
                     if (abs(H0 - depth(k)) < 1d-2) then
                        zevertex(k) = H0 + 0.1d0 - dp(nm(j,k))
                     endif
                  endif
               end do
! Reproject vertex values into DG modes
               ZE(1, J, 1) = 1.d0/3.d0*(zevertex(1) + zevertex(2) + zevertex(3))
               ZE(2, J, 1) = -1.d0/6.d0*(zevertex(1) + zevertex(2)) + 1.d0/3.d0*zevertex(3)
               ZE(3, J, 1) = -0.5d0*zevertex(1) + 0.5d0*zevertex(2)
            enddo

         end subroutine adjust_depth


         subroutine positive_depth(it, irk)
!! Enforce ZE to have positive depth using the algorithm in
!! Shintaro's 2008 paper. There, it is referred to as the operator \(M\Pi_h\).

            use global, only: NOFF, nodecode, uu1, vv1
            use global, only: H0
            use mesh, only: NM, DP
            use mod_sizes, only: MNE
            use DG, only : ze

            implicit none

            integer, intent(in) :: irk, it
            integer :: j, kk, k, m1, m2, m3, inds(3), npos
            real(sz) :: zevertex(3), depth(3), ze_hat(3), depth_avg, depth_hat(3)
            real(sz) :: H1
            real(sz), parameter :: SMALL = 1d-5
            real(sz) :: deltaU, deltaV, zeta_Hmax, hmin

            !call adjust_depth()
            H1 = H0

            do j = 1, MNE
               zevertex = 0.d0

               do KK = 1, 3
                  ZEVERTEX(1) = ZEVERTEX(1) + PHI_CORNER(KK, 1, 1)*ZE(kk, j, irk)
                  ZEVERTEX(2) = ZEVERTEX(2) + PHI_CORNER(KK, 2, 1)*ZE(kk, j, irk)
                  ZEVERTEX(3) = ZEVERTEX(3) + PHI_CORNER(KK, 3, 1)*ZE(kk, j, irk)
               end do

               do k = 1, 3
                  depth(k) = zevertex(k) + DP(NM(j, k))
               end do

               depth_avg = sum(depth)/3.d0

               dry_case: if (all(depth > H0 + SMALL)) then
                  NOFF(j) = 1
                  !nodecode(NM(j, :)) = 1
                  cycle ! move on to the next element
               elseif (depth_avg < 0) then
#if 1
#ifdef CMPI
                  write (*, *) 'PROC ', MYPROC, ' IS ABORTING DUE TO negative depth'
                  call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
                  print*, 'negative depth at timestep ', it, 'at elem ', j
                  stop
#endif
#else
                   ze_hat = H0 - dp(nm(j,:))
                   noff(j) = 0
                   uu1(nm(j,:)) = 0d0
                   vv1(nm(j,:)) = 0d0
#endif
               elseif (depth_avg <= H0 + SMALL) then
                 if (NOFF(j) == 1) then
                   ! If mean value is less than H1, then set the whole element to that depth
                   ze_hat(:) = depth_avg - DP(nm(j, :))
                   NOFF(j) = 0
                   ! reproject into DG basis without changing total mass (mode 1)
                   ZE(2, J, irk) = -1.d0/6.d0*(ze_hat(1) + ze_hat(2)) + 1.d0/3.d0*ze_hat(3)
                   ZE(3, J, irk) = -0.5d0*ze_hat(1) + 0.5d0*ze_hat(2)
                  endif
               else
                  call sort(3, depth, inds)
                  m1 = inds(1)
                  m2 = inds(2)
                  m3 = inds(3)

                  if (abs(h1-depth(m1)) < 1d-12) cycle ! already processed

                  depth_hat(m1) = H1
                  depth_hat(m2) = max(H1, depth(m2) - (depth_hat(m1) - depth(m1))/2.d0)
                  depth_hat(m3) = depth(m3) - (depth_hat(m1) - depth(m1)) - (depth_hat(m2) - depth(m2))

                  ze_hat = depth_hat - DP(nm(j,:))


                  ! wet/dry judgement
                  ! if previously wet, remains wet
                  ! if previously dry, use the criteria below
                  if (NOFF(j) == 0) then
                    zeta_Hmax = ze_hat(maxloc(depth_hat, 1))
                    hmin = minval(dp(nm(j,:)))
                    if (zeta_Hmax - (H0 - hmin) > SMALL) then ! dam break type
                      NOFF(j) = 1
                    else ! flood type
                      NOFF(j) = 0
                    endif
                  endif
! Reproject vertex values into DG modes
! No need to reproject mode 1 since mass is conserved
               ZE(2, J, irk) = -1.d0/6.d0*(ze_hat(1) + ze_hat(2)) + 1.d0/3.d0*ze_hat(3)
               ZE(3, J, irk) = -0.5d0*ze_hat(1) + 0.5d0*ze_hat(2)
               end if dry_case


            end do
            WDFLG = NOFF

         end subroutine positive_depth

#ifndef NDEBUG
         subroutine check_element_depth(it, irk)
!! Loop through elements and check if the depth at any AREA
!! quadrature point is negative, in which case stop the program.

            use mod_sizes, only: MNE
            implicit none

            integer, intent(in) :: it, irk
            integer :: l, i, k
            real(sz) :: ze_in, hb_in, depth

            do l = 1, MNE
               if (.true.) then
                  do I = 1, NAGP(pa)

                     ze_in = 0.d0
                     HB_IN = BATH(I, L, pa)

                     do k = 1, DOFH
                        ZE_IN = ZE_IN + ZE(K, L, irk)*PHI_AREA(K, I, pa)
                     end do

                     depth = ze_in + hb_in

                     if (depth <= 0) then
                        print *, 'negative element depth at timestep ', it
                        print *, 'element ', l
                        print *, 'ze = ', ze_in
                        print *, 'hb_in = ', hb_in
                        stop 5
                     end if

                  end do
               end if
            end do

         end subroutine check_element_depth

         subroutine check_edge_depth(it, irk)
!! Loop through internal edges and check if the depth at any EDGE
!! quadrature point is negative, in which case stop the program.

            implicit none

            integer, intent(in), value :: it, irk
            real(sz) :: depth_in, depth_ex
            real(sz) :: ze_ex, hb_ex, sfac_ex, ze_in
            real(sz) :: sfac_in, hb_in
            !real(sz) q_n_ext,q_t_ext,q_n_int,q_t_int
            integer :: el_in, el_ex
! function
            !real(sz) llf_flux_coupling

            integer :: L, LED_IN, LED_EX, GED, GP_IN, GP_EX, k, i
            !REAL(SZ), PARAMETER :: ZERO = 1.D-12

            do L = 1, NIEDS

!.......Retrieve the global and local edge number

               GED = NIEDN(L)
               LED_IN = NEDSD(1, GED)
               LED_EX = NEDSD(2, GED)

!.......Retrieve the elements which share the edge

               EL_IN = NEDEL(1, GED)
               EL_EX = NEDEL(2, GED)

               do I = 1, NEGP(pa)

                  GP_IN = I
                  GP_EX = NEGP(pa) - I + 1

                  HB_IN = BATHED(GP_IN, LED_IN, EL_IN, pa)
                  SFAC_IN = SFACED(GP_IN, LED_IN, EL_IN, pa)

                  HB_EX = BATHED(GP_EX, LED_EX, EL_EX, pa)
                  SFAC_EX = SFACED(GP_EX, LED_EX, EL_EX, pa)

                  ZE_IN = 0d0
                  ZE_EX = 0d0

                  do K = 1, 3
                     ZE_IN = ZE_IN + ZE(K, EL_IN, irk)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                     ZE_EX = ZE_EX + ZE(K, EL_EX, irk)*PHI_EDGE(K, GP_EX, LED_EX, pa)
                  end do

                  depth_in = ze_in + hb_in
                  depth_ex = ze_ex + hb_ex

                  if (depth_in <= 0 .or. depth_ex <= 0) then
                     print *, 'negative edge depth at timestep ', it
                     print *, 'internal edge ', L
                     print *, 'ze = ', ze_in
                     print *, 'hb_in = ', hb_in
                     stop 5
                  end if
               end do
            end do

         end subroutine check_edge_depth

         subroutine check_bathy(IT, irk)
      !! Check if the bathymetry in the DG basis matches the nodal DP
            use mesh, only: DP, NM
            implicit none

            integer, value :: it, irk
            real(sz) :: vertex(3), dps(3)
            integer :: j, kk, i

            do j = 1, MNE
               vertex = 0.d0
               do i = 1, 3
                  dps(i) = DP(NM(J, i))
               end do

               do KK = 1, 3
                  VERTEX(1) = VERTEX(1) + PHI_CORNER(KK, 1, 1)*HB(kk, j, 1)
                  VERTEX(2) = VERTEX(2) + PHI_CORNER(KK, 2, 1)*HB(kk, j, 1)
                  VERTEX(3) = VERTEX(3) + PHI_CORNER(KK, 3, 1)*HB(kk, j, 1)
               end do

               do i = 1, 3
                  if (abs(vertex(i) - dps(i)) > 1d-8) then
                     print *, 'Bathymetry not matching at element, vertex ', J, i
                     print *, 'hb, dp = ', vertex(i), dps(i)
                     print *, 'at time step ', it
                     stop 6
                  end if
               end do
            end do

         end subroutine check_bathy
#endif
         subroutine sort(n, a, is)
!! Sort the input array `a` and write the corresponding indices into `is`.
            implicit none
            integer, intent(in) :: n
            real(sz), intent(in) :: a(n)
            integer, intent(out) :: is(n)

            integer :: i, j
            real(sz) :: x, b(n)

            b = a
            do i = 1, n
               is(i) = i
            end do

            do i = 2, n
               x = b(i)
               j = i - 1
               do while (j >= 1)
                  if (b(j) <= x) exit
                  b(j + 1) = b(j)
                  is(j + 1) = is(j)
                  j = j - 1
               end do
               b(j + 1) = x
               is(j + 1) = i
            end do
         end subroutine sort


         pure real(sz) function numerical_FLUX(ZE_IN, ZE_EX, HB_IN, HB_EX, U_IN, V_IN, &
                                         U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX)
           use DG, only : fluxtype
           implicit none
            real(sz),  value :: ZE_IN, ZE_EX, HB_IN, HB_EX
            real(sz),  value :: U_IN, V_IN, U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX

           if (fluxtype == 1) then
             numerical_flux = roe_FLUX(ZE_IN, ZE_EX, HB_IN, HB_EX, U_IN, V_IN, &
                                         U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX)
           else
             numerical_flux = llf_FLUX(ZE_IN, ZE_EX, HB_IN, HB_EX, U_IN, V_IN, &
                                         U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX)
             
           endif

         end function numerical_FLUX
         
!
         pure real(sz) function LLF_FLUX(ZE_IN, ZE_EX, HB_IN, HB_EX, U_IN, V_IN, &
                                         U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX)

            implicit none

            real(sz), intent(in), value :: ZE_IN, ZE_EX, HB_IN, HB_EX
            real(sz), intent(in), value :: U_IN, V_IN, U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX

!.....Declare local variables
            real(SZ) :: EIGVALS(6), EIGMAX, JUMP, HT_IN, HT_EX, QX_IN, QY_IN, QX_EX, QY_EX
            real(SZ) :: C_EX, C_IN, F1_NL, FY1_IN, FY1_EX, FX1_IN, FX1_EX, F1_AVG
            real(sz) :: Un_in, Un_ex

!.....Compute the jump in the variables.

            JUMP = ZE_EX - ZE_IN

!.....Compute the total height of the water column

            HT_IN = ZE_IN*NLEQ + HB_IN
            HT_EX = ZE_EX*NLEQ + HB_EX

!.....Compute the momentum flux from the velocities
            QX_IN = HT_IN*U_IN*NLEQ + U_IN*LEQ
            QY_IN = HT_IN*V_IN*NLEQ + V_IN*LEQ
            QX_EX = HT_EX*U_EX*NLEQ + U_EX*LEQ
            QY_EX = HT_EX*V_EX*NLEQ + V_EX*LEQ

!.....Compute continuity fluxes at interior state

            F1_NL = NLEQ + LEQ*HB_IN ! this is just 1 if nolica, nolicat = 1
            FX1_IN = QX_IN*F1_NL*SFAC_IN
            FY1_IN = QY_IN*F1_NL

!.....Compute continuity fluxes at exterior state

            F1_NL = NLEQ + LEQ*HB_EX
            FX1_EX = QX_EX*F1_NL*SFAC_EX
            FY1_EX = QY_EX*F1_NL

!.....Compute the average flux function

            F1_AVG = 0.5d0*((FX1_IN + FX1_EX)*NX + (FY1_IN + FY1_EX)*NY)

!.....Evaluate the eigenvalues at the interior and exterior states

            UN_IN = (U_IN*NX + V_IN*NY)*NLEQ
            C_IN = sqrt(G*HT_IN*(NY**2 + (NX*SFAC_IN)**2)) !srb - spherical coordinate correction
            EIGVALS(1) = abs(UN_IN + C_IN)
            EIGVALS(2) = abs(UN_IN)
            EIGVALS(3) = abs(UN_IN - C_IN)

            UN_EX = (U_EX*NX + V_EX*NY)*NLEQ
            C_EX = sqrt(G*HT_EX*(NY**2 + (NX*SFAC_EX)**2)) !srb - spherical coordinate correction
            EIGVALS(4) = abs(UN_EX + C_EX)
            EIGVALS(5) = abs(UN_EX)
            EIGVALS(6) = abs(UN_EX - C_EX)

!.....Find the maximum eigenvalue (in absolute value)

            EIGMAX = max(EIGVALS(1), EIGVALS(2), EIGVALS(3), &
                         EIGVALS(4), EIGVALS(5), eigvals(6))

!.....Compute the Local Lax Friedrichs Fluxes

            llf_flux = F1_AVG - 0.5d0*EIGMAX*(JUMP)

         end function llf_flux

         subroutine SLOPELIMITER(IRK)

            use DG, only: ze, el_count
            use mod_sizes, only: MNP, MNE

#ifdef CMPI
            use MESSENGER, only: updateR
#endif

            implicit none

            integer, intent(in) :: IRK

            integer, parameter :: blocksize = 16
            integer ::  block_start, block_end
            integer ::  LL, INC1, INC2, INC3, I, J, jj, kk, k, nb, nwl

            real(SZ), dimension(blocksize, 3) :: ZEC, ZEVERTEX, DIF
            real(SZ), dimension(blocksize) :: SUMLOC, SUMDIF, SIGNDIF
            integer, dimension(blocksize) :: KDP
            real(SZ), dimension(blocksize, 3) :: zemin1, zemax1

            real(sz) :: REDFAC(blocksize), REDMAX(blocksize), div(blocksize)
            real(sz) :: dev_un, dev_lim
            real(sz) :: zc
            ! Node bounds, saved between calls (MNP is fixed after prep)
            real(SZ), allocatable, save :: FRONT_L(:), ZE_MIN1(:), ZE_MAX1(:)
            integer, allocatable, save :: nwet_n(:), wel(:)
            integer :: N1, N2, N3, NP, NE

            NP = MNP
            NE = MNE

            if (.not. allocated(ZE_MIN1)) then
               allocate (ZE_MIN1(NP), ZE_MAX1(NP), FRONT_L(NP), nwet_n(NP), wel(MNE))
            end if

            !     MAXIMUM AND MINIMUM OF THE ELEMENT MEANS OVER ALL ELEMENTS SHARING
            !     EACH NODE, and the number of wet elements at each node. One pass
            !     over the elements scattering to their vertices; min/max are exact,
            !     so this equals the former node-by-node gather over ELETAB wherever
            !     ELETAB lists every element at the node. It can miss elements at
            !     nodes whose neighbours tie in angle (coincident weir nodes), and
            !     then the old gather read unset ELETAB entries.

            do I = 1, NP
               ZE_MIN1(I) = 99999.d0
               ZE_MAX1(I) = -99999.d0
               nwet_n(I) = 0
            end do

            do J = 1, NE
               N1 = NM(J, 1)
               N2 = NM(J, 2)
               N3 = NM(J, 3)
               nwet_n(N1) = nwet_n(N1) + noff(J)
               nwet_n(N2) = nwet_n(N2) + noff(J)
               nwet_n(N3) = nwet_n(N3) + noff(J)
               if (lim_wet_only .and. noff(J) == 0) cycle
               zc = ZE(1, J, IRK + 1)
               if (zc < ZE_MIN1(N1)) ZE_MIN1(N1) = zc
               if (zc > ZE_MAX1(N1)) ZE_MAX1(N1) = zc
               if (zc < ZE_MIN1(N2)) ZE_MIN1(N2) = zc
               if (zc > ZE_MAX1(N2)) ZE_MAX1(N2) = zc
               if (zc < ZE_MIN1(N3)) ZE_MIN1(N3) = zc
               if (zc > ZE_MAX1(N3)) ZE_MAX1(N3) = zc
            end do

            ! Front node: belongs to both wet and dry elements (current NOFF)
            do I = 1, NP
               FRONT_L(I) = 0.d0
               if (nwet_n(I) > 0 .and. nwet_n(I) < EL_COUNT(I)) FRONT_L(I) = 1.d0
            end do

#ifdef CMPI
            call UPDATER(ZE_MIN1, ZE_MAX1, FRONT_L, 3)
#endif

            !     LIST OF WET ELEMENTS (dry ones are not limited). Elements are
            !     processed in blocks of blocksize from this list: each element's
            !     limiting is a long serial chain (3 passes x 3 vertices, with a
            !     divide), and interleaving a block of elements hides its latency.
            nwl = 0
            do i = 1, NE
               if (noff(i) == 0) cycle ! DON'T COUNT DRY ELEMENTS  sb 02/26/07
               nwl = nwl + 1
               wel(nwl) = i
            end do

            do j = 1, nwl, blocksize
               block_start = j
               block_end = min(nwl, j + blocksize - 1)
               nb = block_end - block_start + 1

               !$omp simd
               simd1: do jj = 1, nb
                  i = wel(block_start + jj - 1)
                  N1 = NM(I, 1)
                  N2 = NM(I, 2)
                  N3 = NM(I, 3)

                  ZEC(jj, 1) = ZE(1, I, IRK + 1)
                  ZEC(jj, 2) = ZE(2, I, IRK + 1)
                  ZEC(jj, 3) = ZE(3, I, IRK + 1)

                  ZEMAX1(jj, 1) = ZE_MAX1(N1)
                  ZEMIN1(jj, 1) = ZE_MIN1(N1)
                  ZEMAX1(jj, 2) = ZE_MAX1(N2)
                  ZEMIN1(jj, 2) = ZE_MIN1(N2)
                  ZEMAX1(jj, 3) = ZE_MAX1(N3)
                  ZEMIN1(jj, 3) = ZE_MIN1(N3)

                  !     COMPUTE THE VERTEX VALUES

                  ZEVERTEX(jj, 1) = ZEC(jj, 1)
                  ZEVERTEX(jj, 2) = ZEC(jj, 1)
                  ZEVERTEX(jj, 3) = ZEC(jj, 1)
                  do KK = 2, 3
                     ZEVERTEX(jj, 1) = ZEVERTEX(jj, 1) + PHI_CORNER(KK, 1, 1)*ZEC(jj, KK)
                     ZEVERTEX(jj, 2) = ZEVERTEX(jj, 2) + PHI_CORNER(KK, 2, 1)*ZEC(jj, KK)
                     ZEVERTEX(jj, 3) = ZEVERTEX(jj, 3) + PHI_CORNER(KK, 3, 1)*ZEC(jj, KK)
                  end do

                  !     RESET THE VERTEX VALUE TO BE LESS THAN OR EQUAL TO THE MAX AND
                  !     GREATER THAN OR EQUAL TO THE MIN AT THAT VERTEX
                  !
                  ZEVERTEX(jj, 1) = DMAX1(DMIN1(ZEVERTEX(jj, 1), ZEMAX1(jj, 1)), ZEMIN1(jj, 1))
                  ZEVERTEX(jj, 2) = DMAX1(DMIN1(ZEVERTEX(jj, 2), ZEMAX1(jj, 2)), ZEMIN1(jj, 2))
                  ZEVERTEX(jj, 3) = DMAX1(DMIN1(ZEVERTEX(jj, 3), ZEMAX1(jj, 3)), ZEMIN1(jj, 3))
               end do simd1

               !     LOOP OVER THE VERTICES 3 TIMES
               !     IF THE VALUE AT THE VERTEX IS ABOVE (BELOW) THE MAX (MIN) AT THAT
               !     VERTEX THEN SUBTRACT OFF THE DIFFERENCE AND ADD IT TO THE OTHER
               !     VERTICES
               !
               do LL = 1, 3
                  !$omp simd
                  simd2: do jj = 1, nb
                     SUMLOC(jj) = (ZEVERTEX(jj, 1) + ZEVERTEX(jj, 2) + ZEVERTEX(jj, 3))/3.0d0
                     SUMDIF(jj) = (SUMLOC(jj) - ZEC(jj, 1))*3.0d0
                     SIGNDIF(jj) = DSIGN(1.d0, SUMDIF(jj))
                     DIF(jj, 1) = (ZEVERTEX(jj, 1) - ZEC(jj, 1))*SIGNDIF(jj)
                     DIF(jj, 2) = (ZEVERTEX(jj, 2) - ZEC(jj, 1))*SIGNDIF(jj)
                     DIF(jj, 3) = (ZEVERTEX(jj, 3) - ZEC(jj, 1))*SIGNDIF(jj)
                     INC1 = 0
                     if (DIF(jj, 1) > 0) INC1 = 1
                     INC2 = 0
                     if (DIF(jj, 2) > 0) INC2 = 1
                     INC3 = 0
                     if (DIF(jj, 3) > 0) INC3 = 1
                     KDP(jj) = INC1 + INC2 + INC3
                  end do simd2
                  !
                  !$omp simd
                  simd3: do jj = 1, nb
                     do K = 1, 3
                        DIV(jj) = DMAX1(1.d0, DFLOAT(KDP(jj)))
                        if (DIF(jj, K) > 0) then
                           REDFAC(jj) = SUMDIF(jj)*SIGNDIF(jj)/DIV(jj)
                           KDP(jj) = KDP(jj) - 1
                        else
                           REDFAC(jj) = 0
                        end if
                        if (SIGNDIF(jj) > 0) then
                           REDMAX(jj) = ZEVERTEX(jj, K) - ZEMIN1(jj, K)
                        else
                           REDMAX(jj) = ZEMAX1(jj, K) - ZEVERTEX(jj, K)
                        end if
                        REDFAC(jj) = DMIN1(REDFAC(jj), REDMAX(jj))
                        SUMDIF(jj) = SUMDIF(jj) - REDFAC(jj)*SIGNDIF(jj)
                        ZEVERTEX(jj, K) = ZEVERTEX(jj, K) - REDFAC(jj)*SIGNDIF(jj)
                     end do
                  end do simd3
               end do
               !$omp simd
               simd4: do jj = 1, nb
                  i = wel(block_start + jj - 1)
                  if (lim_skip_front) then
                     if (FRONT_L(NM(I, 1)) + FRONT_L(NM(I, 2)) + FRONT_L(NM(I, 3)) > 0.d0) cycle
                  end if
                  if (lim_wet_only .and. ZE_MIN1(NM(I, 1)) > ZE_MAX1(NM(I, 1))) cycle
                  ! Front elements keep at least a fraction lim_noflat_tol of their
                  ! unlimited slope (vertex deviation from the mean), so the limiter
                  ! cannot flatten them and remove their pressure gradient.
                  if (lim_noflat_tol > 0.d0) then
                     if (FRONT_L(NM(I, 1)) + FRONT_L(NM(I, 2)) + FRONT_L(NM(I, 3)) > 0.d0) then
                        dev_un = 0.d0
                        do k = 1, 3
                           dev_un = max(dev_un, abs(PHI_CORNER(2, k, 1)*ZEC(jj, 2) + &
                                                    PHI_CORNER(3, k, 1)*ZEC(jj, 3)))
                        end do
                        dev_lim = maxval(abs(ZEVERTEX(jj, :) - ZEC(jj, 1)))
                        if (dev_un > 0.d0 .and. dev_lim < lim_noflat_tol*dev_un) then
                           if (.not. lim_noflat_keep) then
                              ZE(2, I, IRK + 1) = lim_noflat_tol*ZEC(jj, 2)
                              ZE(3, I, IRK + 1) = lim_noflat_tol*ZEC(jj, 3)
                           end if
                           cycle
                        end if
                     end if
                  end if

                  ZE(2, I, IRK + 1) = -1.d0/6.d0*(ZEVERTEX(jj, 1) + ZEVERTEX(jj, 2)) &
                                      + 1.d0/3.d0*ZEVERTEX(jj, 3)
                  ZE(3, I, IRK + 1) = -.5d0*ZEVERTEX(jj, 1) + .5d0*ZEVERTEX(jj, 2)
               end do simd4

            end do

         end subroutine SLOPELIMITER

      pure function roe_flux(ze_in,ze_ex,hb_in, hb_ex, ux_in, uy_in, &
       ux_ex, uy_ex, nx, ny, sfac_in, sfac_ex)
      

      use dg, only : g2root, leq, nleq
      use ADC_CONSTANTS, only :  G

      IMPLICIT NONE

      real(sz), value :: ze_in,ze_ex,hb_in, hb_ex, ux_in, uy_in, &
       ux_ex, uy_ex, nx, ny, sfac_in, sfac_ex
      real(sz) :: roe_flux

!.....Declare local variables

      real(sz) :: f_hat, g_hat, h_hat, qx_in, qx_ex, qy_in, qy_ex
      REAL(SZ) C_ROE,U_ROE,V_ROE,EIGVAL(4),RI(4,4),LE(4,4),A_ROE(4,4), jump(3)
      real(sz) :: u_in, u_ex, v_in, v_ex, ht_in, ht_ex, f_avg, g_avg, h_avg
      real(sz) :: fx_in, fx_ex, fy_in, fy_ex, gx_in, gx_ex, gy_in, gy_ex
      real(sz) :: hx_in, hx_ex, hy_in, hy_ex
      INTEGER II,GED,ll,w,IT,kk,jj,MM,fast
      REAL(SZ) DEN, U_AVG, V_AVG, VEL_NORMAL, q_RoeX, q_RoeY, q_Roe
      Real(SZ) bedX_IN,bedX_EX,dtildeQx(4),dtildeQy(4)
      Real(SZ) lambda4_IN,lambda4_EX
      Real(SZ) rVncU,rVncV,lambda1_IN,lambda1_EX,lambda2_IN,lambda2_EX
      Real(SZ) lambda3_IN,lambda3_EX,Select_IN,Select_EX
      Real T1, T2, T3, T4
      Real(SZ) chi,alpha_0,beta_0,gamma1,gamma2,gamma3,gamma4
      Real(SZ) iot,iot2,iot3,iot4,iot5,J6,J7,J8,bigA,bigB
      Real(SZ) bigD,bigE,bigF,J9,epsilon,test_g,xi
      real(sz) nleqg, ifnlfa, ifnlct

      NLEQG = NLEQ * G
      ifnlfa = nleq
      ifnlct = nleq
      
!.....Compute the total height of the water column

      HT_IN = ZE_IN*IFNLFA + HB_IN
      HT_EX = ZE_EX*IFNLFA + HB_EX

      qx_in = ux_in * ht_in
      qx_ex = ux_ex * ht_ex
      qy_in = uy_in * ht_in
      qy_ex = uy_ex * ht_ex

!.....Compute the velocities in the x and y directions

      U_IN = QX_IN/HT_IN
      U_EX = QX_EX/HT_EX

      V_IN = QY_IN/HT_IN
      V_EX = QY_EX/HT_EX

!.....Compute the Roe averaged variables

      T1    = SQRT(HT_IN)
      T2    = SQRT(HT_EX)
      T3    = SQRT(HT_IN + HT_EX)
      T4    = 1.0/(T1 + T2)
      C_ROE = G2ROOT*T3*SQRT(NY**2 + (NX*SFAC_IN)**2) !srb - spherical coordinate correction
      U_ROE = T4*(U_IN*T1 + U_EX*T2)
      V_ROE = T4*(V_IN*T1 + V_EX*T2)

!.....Evaluate the eigenvalues at the Roe averaged variables

      EIGVAL(2) = (U_ROE*NX + V_ROE*NY)*IFNLCT
      EIGVAL(1) = EIGVAL(2) + C_ROE
      EIGVAL(3) = EIGVAL(2) - C_ROE

      !eigmax = max(abs(EIGVAL(1)),abs(EIGVAL(2)),abs(EIGVAL(3)))
      !cfl_max = max(EIGMAX,cfl_max)
      
!.....Evaluate right eigenvectors at Roe averaged variables

      RI(1,1) = 1.0
      RI(2,1) = U_ROE*IFNLCT + (IFNLCT*C_ROE +  &
               (1.0-IFNLCT)*G/C_ROE)*NX*SFAC_IN !srb - spherical coordinate correction
      RI(3,1) = V_ROE*IFNLCT + (IFNLCT*C_ROE + (1.0-IFNLCT)*G/C_ROE)*NY

      RI(1,2) = 0.0
      RI(2,2) = -NY
      RI(3,2) =  NX*SFAC_IN

      RI(1,3) = 1.0
      RI(2,3) = U_ROE*IFNLCT - (IFNLCT*C_ROE +  &
               (1.0-IFNLCT)*G/C_ROE)*NX*SFAC_IN !srb - spherical coordinate correction
      RI(3,3) = V_ROE*IFNLCT - (IFNLCT*C_ROE + (1.0-IFNLCT)*G/C_ROE)*NY

!.....Evaluate left eigenvectors at Roe averaged variables

      DEN = 1.0/(RI(2,2)*RI(3,3)-RI(2,3)*RI(3,2)+RI(2,1)*RI(3,2) &
          -RI(3,1)*RI(2,2))

      LE(1,1) =  DEN*( RI(2,2)*RI(3,3)-RI(2,3)*RI(3,2) )
      LE(1,2) =  DEN*RI(3,2)
      LE(1,3) = -DEN*RI(2,2)

      LE(2,1) = -DEN*( RI(2,1)*RI(3,3)-RI(2,3)*RI(3,1) )
      LE(2,2) =  DEN*( RI(3,3)-RI(3,1) )
      LE(2,3) = -DEN*( RI(2,3)-RI(2,1) )

      LE(3,1) =  DEN*( RI(2,1)*RI(3,2) - RI(2,2)*RI(3,1) )
      LE(3,2) = -DEN*RI(3,2)
      LE(3,3) =  DEN*RI(2,2)

!.....Compute the Roe matrix

      DO II = 1,3

         A_ROE(II,1) = RI(II,1)*ABS(EIGVAL(1))*LE(1,1) + &
                      RI(II,2)*ABS(EIGVAL(2))*LE(2,1) + &
                      RI(II,3)*ABS(EIGVAL(3))*LE(3,1)

         A_ROE(II,2) = RI(II,1)*ABS(EIGVAL(1))*LE(1,2) + &
                      RI(II,2)*ABS(EIGVAL(2))*LE(2,2) + &
                      RI(II,3)*ABS(EIGVAL(3))*LE(3,2)

         A_ROE(II,3) = RI(II,1)*ABS(EIGVAL(1))*LE(1,3) + &
                      RI(II,2)*ABS(EIGVAL(2))*LE(2,3) + &
                      RI(II,3)*ABS(EIGVAL(3))*LE(3,3)

      ENDDO

!.....Compute continuity fluxes at exterior state

      FX_EX = (IFNLCT*QX_EX + (1.0-IFNLCT)*QX_EX*HT_EX)*SFAC_EX
      FY_EX = IFNLCT*QY_EX + (1.0-IFNLCT)*QY_EX*HT_EX

!.....Compute x momentum fluxes at exterior state

      GX_EX = IFNLCT*(QX_EX*QX_EX/(HB_EX + ZE_EX) + &
      0.5D0*G*(ZE_EX*ZE_EX + 2.0*ZE_EX*HB_EX)) + (1.0-IFNLCT)*G*ZE_EX
      GX_EX = GX_EX*SFAC_EX
      GY_EX = IFNLCT*QX_EX*QY_EX/(HB_EX + ZE_EX)

!.....Compute y momentum fluxes at exterior state

      HX_EX = (IFNLCT*QX_EX*QY_EX/(HB_EX + ZE_EX))*SFAC_EX
      HY_EX = IFNLCT*(QY_EX*QY_EX/(HB_EX + ZE_EX) + &
      0.5D0*G*(ZE_EX*ZE_EX + 2.0*ZE_EX*HB_EX)) + (1.0-IFNLCT)*G*ZE_EX

!.....Compute continuity fluxes at interior state

      FX_IN = (IFNLCT*QX_IN + (1.0-IFNLCT)*QX_IN*HT_IN)*SFAC_IN
      FY_IN = IFNLCT*QY_IN + (1.0-IFNLCT)*QY_IN*HT_IN

!.....Compute x momentum fluxes at interior state

      GX_IN = IFNLCT*(QX_IN*QX_IN/(HB_IN + ZE_IN) + &
      0.5D0*G*(ZE_IN*ZE_IN + 2.0*ZE_IN*HB_IN)) + (1.0-IFNLCT)*G*ZE_IN

      GX_IN = GX_IN*SFAC_IN
      GY_IN = IFNLCT*QX_IN*QY_IN/(HB_IN + ZE_IN)

!.....Compute y momentum fluxes at interior state

      HX_IN = (IFNLCT*QX_IN*QY_IN/(HB_IN + ZE_IN))*SFAC_IN
      HY_IN = IFNLCT*(QY_IN*QY_IN/(HB_IN + ZE_IN) + &
      0.5D0*G*(ZE_IN*ZE_IN + 2.0*ZE_IN*HB_IN)) + (1.0-IFNLCT)*G*ZE_IN

!.....Compute the average flux in the normal direction

      F_AVG = 0.5D0*((FX_IN + FX_EX)*NX + (FY_IN + FY_EX)*NY)
      G_AVG = 0.5D0*((GX_IN + GX_EX)*NX + (GY_IN + GY_EX)*NY)
      H_AVG = 0.5D0*((HX_IN + HX_EX)*NX + (HY_IN + HY_EX)*NY)

! c$$$      eigmax = max(abs(0.5D0*((FX_IN + FX_EX) + (FY_IN + FY_EX))),
! c$$$     &     abs( 0.5D0*((GX_IN + GX_EX) + (GY_IN + GY_EX))),
! c$$$     &     abs( 0.5D0*((HX_IN + HX_EX) + (HY_IN + HY_EX))) )
      
! c$$$      cfl_max = max(EIGMAX,cfl_max)

!.....Compute the jump in the variables

      JUMP(1) = ZE_EX - ZE_IN
      JUMP(2) = QX_EX - QX_IN
      JUMP(3) = QY_EX - QY_IN

!.....Compute the Roe flux

      F_HAT = F_AVG - 0.5D0*(A_ROE(1,1)*JUMP(1) + A_ROE(1,2)*JUMP(2) + &
          A_ROE(1,3)*JUMP(3) )

      !cfl_max = max(abs(F_HAT),abs(G_HAT),abs(H_HAT),cfl_max)

     roe_flux = f_hat
      end function
    end module dg_integration
