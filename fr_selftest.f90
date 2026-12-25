! =====================================================================
!  Verification utilities for the FR(g_DG)-BR2 scheme, the divergence
!  cleaning and the implicit time stepping.  Run with the environment
!  variable SDSD_SELFTEST set:
!
!    SDSD_SELFTEST=1  operator consistency  R_h(q) - R_exact(q) for a smooth
!                     manufactured field that satisfies the boundary
!                     conditions (also works with ischeme = 0)
!    SDSD_SELFTEST=2  solution convergence: time-dependent manufactured
!                     solution Q = q(x) cos(w t), classical RK4
!                     (SDSD_TEND, SDSD_DT in seconds)
!    SDSD_SELFTEST=3  divergence cleaning: symmetry of H = D^T M D and
!                     cleaning of a field with a non-solenoidal perturbation
!    SDSD_SELFTEST=4  implicit time stepping against a small-step RK4
!                     reference (SDSD_TEND, SDSD_DT), prescribed solar flow
!    SDSD_SELFTEST=5  spectral radius of the residual operator (power
!                     iteration) -> explicit time-step limit of the scheme
!
!  The tests are meant for CPU builds (they work on host arrays).
!  Tests 1 and 2 replace the prescribed flow and resistivity by smooth
!  analytic fields so that the formal order of the scheme can be seen.
! =====================================================================

subroutine fr_selftest
    use setup3d
    implicit none
    include 'mpif.h'

    character(64) :: cval
    integer :: mode, ic, is, js, ks, v, x, nstep, istep, st, ios
    double precision :: tend, dts, tt, om, e(numv), eg(numv), nrm(numv), nrmg(numv), xx(3), qq(numv), rr(numv), gq(numv, 3)
    double precision :: eg2(2), e2(2), wq, vol, volg, U0, eta0, kq, ku, t0, t1, errn, refn, im_dot, h, dtsave
    double precision, allocatable, dimension(:, :, :, :, :) :: qex, rex, Qa, Kacc
    double precision, parameter :: rkc(4) = (/0d0, 0.5d0, 0.5d0, 1d0/)
    integer :: itsave

    call get_environment_variable('SDSD_SELFTEST', cval, status=ios)
    if (ios .ne. 0) return
    read (cval, *, iostat=ios) mode
    if (ios .ne. 0) return

    tend = 1d6; dts = 2d3
    call get_environment_variable('SDSD_TEND', cval, status=ios)
    if (ios .eq. 0) read (cval, *) tend
    call get_environment_variable('SDSD_DT', cval, status=ios)
    if (ios .eq. 0) read (cval, *) dts

    U0 = 1d3; eta0 = 1d12; kq = 4d0; ku = 3d0
    !$acc update host(XXsolu, XXfluxi, XXfluxj, XXfluxk, Jac, Q)
    if (rank .eq. 0) write (*, '(a,i2)') ' ===== SDSD self test, mode ', mode

    if (mode .eq. 1 .or. mode .eq. 2) then
        if (ischeme == 1 .and. rank .eq. 0) then
            write (*, '(a,10f12.7)') ' SP  xi   :', Xs
            write (*, '(a,10f12.7)') ' g_L''(xi) :', frgL
            write (*, '(a,10f12.7)') ' g_R''(xi) :', frgR
        end if
        call set_smooth_flow
        allocate (qex(numv, N, N, N, NCELL), rex(numv, N, N, N, NCELL))
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            xx(:) = XXsolu(:, is, js, ks, ic)
            call qexact(xx, qq)
            call rexact(xx, rr)
            qex(:, is, js, ks, ic) = qq(:)
            rex(:, is, js, ks, ic) = rr(:)
        end do
        end do
        end do
        end do
    end if

    select case (mode)

    case (1)
        Q = qex
        !$acc update device(Q)
        call compresid
        !$acc update host(resid, nablaQs)
        e = 0d0; nrm = 0d0; e2 = 0d0
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            wq = Jac(is, js, ks, ic)
            if (ischeme == 1) wq = wq*frw(is)*frw(js)*frw(ks)
            e(:) = e(:) + wq*(resid(:, is, js, ks, ic) - rex(:, is, js, ks, ic))**2
            nrm(:) = nrm(:) + wq*rex(:, is, js, ks, ic)**2
            xx(:) = XXsolu(:, is, js, ks, ic)
            call gexact(xx, gq)
            do x = 1, 3
                do v = 1, 3
                    e2(1) = e2(1) + wq*(nablaQs(v, x, is, js, ks, ic) - gq(v, x))**2
                    e2(2) = e2(2) + wq*gq(v, x)**2
                end do
            end do
        end do
        end do
        end do
        end do
        call MPI_ALLREDUCE(e, eg, numv, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
        call MPI_ALLREDUCE(nrm, nrmg, numv, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
        call MPI_ALLREDUCE(e2, eg2, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
        if (rank .eq. 0) then
            write (*, '(a,i8,a,i2)') ' cells ', NCELLGLOB, '  N ', N
            write (*, '(a,ES12.4)') ' relative L2 error of grad(B)         : ', sqrt(eg2(1)/eg2(2))
            write (*, '(a,ES12.4)') ' relative L2 error of the B residual  : ', sqrt(sum(eg(1:3))/sum(nrmg(1:3)))
            write (*, '(a,ES12.4)') ' relative L2 error of the psi residual: ', sqrt(eg(4)/nrmg(4))
        end if

    case (2)
        allocate (Qa(numv, N, N, N, NCELL), Kacc(numv, N, N, N, NCELL))
        om = 1d0/tend
        nstep = ceiling(tend/dts)
        dts = tend/nstep
        Q = qex
        tt = 0d0
        t0 = mpi_wtime()
        do istep = 1, nstep
            Qa = Q
            Kacc = 0d0
            do st = 1, 4
                if (st > 1) Q = Qa + rkc(st)*dts*resid
                !$acc update device(Q)
                call compresid
                !$acc update host(resid)
                h = tt + rkc(st)*dts
                ! forcing so that q(x) cos(w t) is the exact solution
                resid = resid - om*sin(om*h)*qex - cos(om*h)*rex
                if (st == 1 .or. st == 4) then
                    Kacc = Kacc + resid/6d0
                else
                    Kacc = Kacc + resid/3d0
                end if
            end do
            Q = Qa + dts*Kacc
            tt = tt + dts
            if (rank .eq. 0 .and. mod(istep, max(nstep/10, 1)) == 0) write (*, '(a,i7,a,i7)') '   step ', istep, ' / ', nstep
        end do
        t1 = mpi_wtime()
        e = 0d0; nrm = 0d0
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            wq = Jac(is, js, ks, ic)
            if (ischeme == 1) wq = wq*frw(is)*frw(js)*frw(ks)
            e(:) = e(:) + wq*(Q(:, is, js, ks, ic) - cos(om*tt)*qex(:, is, js, ks, ic))**2
            nrm(:) = nrm(:) + wq*(cos(om*tt)*qex(:, is, js, ks, ic))**2
        end do
        end do
        end do
        end do
        call MPI_ALLREDUCE(e, eg, numv, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
        call MPI_ALLREDUCE(nrm, nrmg, numv, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
        if (rank .eq. 0) then
            write (*, '(a,i8,a,i2,a,ES10.3,a,i7,a,f8.1,a)') ' cells ', NCELLGLOB, '  N ', N, '  dt ', dts, &
                '  steps ', nstep, '  (', t1 - t0, ' s)'
            write (*, '(a,ES12.4)') ' relative L2 error of B   at t_end: ', sqrt(sum(eg(1:3))/sum(nrmg(1:3)))
            write (*, '(a,ES12.4)') ' relative L2 error of psi at t_end: ', sqrt(eg(4)/nrmg(4))
        end if

    case (3)
        call dc_selftest
        ! add a non-solenoidal perturbation (2 %) to the initial field and clean it
        !$acc update host(Q)
        errn = sqrt(im_dot(Q, Q)/(dble(NCELLGLOB)*N*N*N))
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            xx(:) = XXsolu(:, is, js, ks, ic)/ROUTLET
            Q(1, is, js, ks, ic) = Q(1, is, js, ks, ic) + 0.02d0*errn*sin(6d0*xx(1))*cos(5d0*xx(2))
            Q(2, is, js, ks, ic) = Q(2, is, js, ks, ic) + 0.02d0*errn*sin(4d0*xx(2) + 1d0)*cos(7d0*xx(3))
            Q(3, is, js, ks, ic) = Q(3, is, js, ks, ic) + 0.02d0*errn*sin(5d0*xx(3) + 2d0)*cos(6d0*xx(1))
        end do
        end do
        end do
        end do
        !$acc update device(Q)
        allocate (Qa(numv, N, N, N, NCELL))
        Qa = Q
        dc_trig = 0d0; dc_tol = 0d0
        do st = 1, 4
            call divclean(1)
        end do
        !$acc update host(Q)
        Qa = Q - Qa
        refn = sqrt(im_dot(Qa, Qa)/(dble(NCELLGLOB)*N*N*N))
        if (rank .eq. 0) write (*, '(a,ES12.4,a,ES12.4)') ' RMS change of B by the cleaning: ', refn, &
            '   RMS of B: ', errn
        call fr_getGlobDivB(refn)
        if (rank .eq. 0) write (*, '(a,ES12.4)') ' RMS div(B) recomputed by the flow solver operator: ', refn

    case (4)
        ! reference: RK4 with a small step on the actual (solar) flow
        allocate (Qa(numv, N, N, N, NCELL), Kacc(numv, N, N, N, NCELL), qex(numv, N, N, N, NCELL))
        !$acc update host(Q)
        qex = Q
        call get_environment_variable('SDSD_DTREF', cval, status=ios)
        h = 200d0
        if (ios .eq. 0) read (cval, *) h
        nstep = ceiling(tend/h)
        h = tend/nstep
        do istep = 1, nstep
            Qa = Q
            Kacc = 0d0
            do st = 1, 4
                if (st > 1) Q = Qa + rkc(st)*h*resid
                !$acc update device(Q)
                call compresid
                !$acc update host(resid)
                if (st == 1 .or. st == 4) then
                    Kacc = Kacc + resid/6d0
                else
                    Kacc = Kacc + resid/3d0
                end if
            end do
            Q = Qa + h*Kacc
        end do
        Qa = Q
        refn = sqrt(im_dot(Qa, Qa))
        Kacc = Qa - qex
        if (rank .eq. 0) write (*, '(a,i7,a,ES10.3,a,ES12.4)') ' RK4 reference: ', nstep, ' steps of ', h, &
            ' s;  relative change of Q over the interval: ', sqrt(im_dot(Kacc, Kacc))/refn
        dtsave = dt; itsave = itime
        do st = 1, 2
            if (st == 2) dts = 0.5d0*dts
            nstep = nint(tend/dts)
            dt = tend/nstep
            Q = qex
            !$acc update device(Q)
            im_nkrylov_tot = 0; im_nnewton_tot = 0; im_nsolve_tot = 0
            t0 = mpi_wtime()
            do istep = 1, nstep
                call implicit_step
            end do
            t1 = mpi_wtime()
            !$acc update host(Q)
            Kacc = Q - Qa
            errn = sqrt(im_dot(Kacc, Kacc))/refn
            if (rank .eq. 0) write (*, '(a,i2,a,ES10.3,a,i6,a,ES12.4,a,f7.2,a,f7.2,a,f8.1,a)') ' itime ', itime, '  dt ', dt, &
                '  steps ', nstep, '  rel. error vs RK4 ', errn, '  GMRES its/solve ', &
                dble(im_nkrylov_tot)/max(im_nsolve_tot, 1), '  Newton its/solve ', &
                dble(im_nnewton_tot)/max(im_nsolve_tot, 1), '  (', t1 - t0, ' s)'
        end do
        dt = dtsave

    case (5)
        ! spectral radius of the semi-discrete operator (power iteration on
        ! the linear residual) -> estimate of the explicit time-step limit
        allocate (Qa(numv, N, N, N, NCELL))
        !$acc update host(Q)
        refn = sqrt(im_dot(Q, Q))
        errn = 0d0
        do istep = 1, 80
            Q = Q/refn
            !$acc update device(Q)
            call compresid
            !$acc update host(resid)
            Q = resid
            refn = sqrt(im_dot(Q, Q))
            if (istep > 60) errn = max(errn, refn)
        end do
        if (rank .eq. 0) then
            write (*, '(a,i8,a,i2,a,i2)') ' cells ', NCELLGLOB, '  N ', N, '  ischeme ', ischeme
            write (*, '(a,ES12.4,a)') ' spectral radius of the residual operator ~ ', errn, ' 1/s'
            write (*, '(a,ES12.4,a)') ' explicit step limit ~ C_RK / rho; with C_RK = 2.8 (RK4):  dt < ', 2.8d0/errn, ' s'
        end if

    end select

    call MPI_FINALIZE(IERROR)
    stop

contains

    subroutine uexact(xp, u, et)
        double precision, intent(in) :: xp(3)
        double precision, intent(out) :: u(3), et
        double precision :: y(3)
        y = ku*xp/ROUTLET
        u(1) = U0*sin(y(2))
        u(2) = U0*sin(y(3) + 1d0)
        u(3) = U0*sin(y(1) + 2d0)
        et = eta0*(1d0 + 0.3d0*sin(y(1))*cos(y(3)))
    end subroutine uexact

    subroutine qexact(xp, q)
        ! smooth field with  B_r = 0, d(r B_t)/dr = 0 at the base and
        ! B_t = 0, psi = 0 at the top
        double precision, intent(in) :: xp(3)
        double precision, intent(out) :: q(numv)
        double precision :: r, rh(3), s, a(3), y(3), fs, gs, P, B0
        B0 = 1d3
        r = sqrt(xp(1)**2 + xp(2)**2 + xp(3)**2)
        rh = xp/r
        s = (r - RINLET)/(ROUTLET - RINLET)
        y = kq*rh
        a(1) = sin(y(2) + 0.3d0)
        a(2) = cos(y(3))
        a(3) = sin(y(1) - 0.7d0)
        a = a - (a(1)*rh(1) + a(2)*rh(2) + a(3)*rh(3))*rh
        fs = (1d0 - s*s)**2
        gs = s*s
        P = 1.5d0 + cos(y(1))*sin(y(2) + 0.5d0)
        q(1:3) = B0*((RINLET/r)*fs*a(:) + gs*P*rh(:))
        q(4) = 0.2d0*B0*(1d0 - s)*cos(y(3))*(1d0 + s)
    end subroutine qexact

    subroutine gexact(xp, g)
        ! gradient of the manufactured field (4th-order central differences)
        double precision, intent(in) :: xp(3)
        double precision, intent(out) :: g(numv, 3)
        double precision :: xa(3), q1(numv), q2(numv), q3(numv), q4(numv), hh
        integer :: j
        hh = 2d-4*ROUTLET
        do j = 1, 3
            xa = xp; xa(j) = xp(j) + hh; call qexact(xa, q1)
            xa = xp; xa(j) = xp(j) - hh; call qexact(xa, q2)
            xa = xp; xa(j) = xp(j) + 2d0*hh; call qexact(xa, q3)
            xa = xp; xa(j) = xp(j) - 2d0*hh; call qexact(xa, q4)
            g(:, j) = (8d0*(q1 - q2) - (q3 - q4))/(12d0*hh)
        end do
    end subroutine gexact

    subroutine fluxexact(xp, T)
        ! T(i,j) = F_inv - F_vis of the GLM induction system, T(4,j) = c_h B_j
        double precision, intent(in) :: xp(3)
        double precision, intent(out) :: T(numv, 3)
        double precision :: q(numv), g(numv, 3), u(3), et, ch
        integer :: i, j
        call qexact(xp, q)
        call gexact(xp, g)
        call uexact(xp, u, et)
        ch = wspd*umax_g
        do j = 1, 3
            do i = 1, 3
                T(i, j) = u(j)*q(i) - u(i)*q(j) - et*(g(i, j) - g(j, i))
            end do
            T(j, j) = T(j, j) + ch*q(4)
            T(4, j) = ch*q(j)
        end do
    end subroutine fluxexact

    subroutine rexact(xp, r)
        ! exact right-hand side  -div(T) - M
        double precision, intent(in) :: xp(3)
        double precision, intent(out) :: r(numv)
        double precision :: xa(3), T1(numv, 3), T2(numv, 3), T3(numv, 3), T4(numv, 3), q(numv), g(numv, 3), u(3), et, hh, divB
        integer :: j
        hh = 2d-4*ROUTLET
        r = 0d0
        do j = 1, 3
            xa = xp; xa(j) = xp(j) + hh; call fluxexact(xa, T1)
            xa = xp; xa(j) = xp(j) - hh; call fluxexact(xa, T2)
            xa = xp; xa(j) = xp(j) + 2d0*hh; call fluxexact(xa, T3)
            xa = xp; xa(j) = xp(j) - 2d0*hh; call fluxexact(xa, T4)
            r(:) = r(:) - (8d0*(T1(:, j) - T2(:, j)) - (T3(:, j) - T4(:, j)))/(12d0*hh)
        end do
        call qexact(xp, q)
        call gexact(xp, g)
        call uexact(xp, u, et)
        divB = g(1, 1) + g(2, 2) + g(3, 3)
        r(1:3) = r(1:3) - divB*u(1:3) - q(1:3)*magDecayInv
        r(4) = r(4) - alpha*q(4) - (g(4, 1)*u(1) + g(4, 2)*u(2) + g(4, 3)*u(3))
    end subroutine rexact

    subroutine set_smooth_flow
        integer :: i, j, k, c
        double precision :: xp(3), u(3), et
        do c = 1, NCELL
            do k = 1, N
            do j = 1, N
            do i = 1, N
                xp = XXsolu(:, i, j, k, c); call uexact(xp, u, et)
                preUsp(:, i, j, k, c) = u; etasp(i, j, k, c) = et
            end do
            end do
            end do
            do k = 1, N
            do j = 1, N
            do i = 1, N + 1
                xp = XXfluxi(:, i, j, k, c); call uexact(xp, u, et)
                preUifp(:, i, j, k, c) = u; etaifp(i, j, k, c) = et
                xp = XXfluxj(:, j, i, k, c); call uexact(xp, u, et)
                preUjfp(:, j, i, k, c) = u; etajfp(j, i, k, c) = et
                xp = XXfluxk(:, j, k, i, c); call uexact(xp, u, et)
                preUkfp(:, j, k, i, c) = u; etakfp(j, k, i, c) = et
            end do
            end do
            end do
        end do
        umax_g = U0*sqrt(3d0)
        !$acc update device(preUsp, preUifp, preUjfp, preUkfp, etasp, etaifp, etajfp, etakfp, umax_g)
    end subroutine set_smooth_flow

end subroutine fr_selftest
