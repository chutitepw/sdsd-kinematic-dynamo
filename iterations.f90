subroutine ITERATIONS
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: rkt, checkstat, ic, is, js, ks, k, i, ipert, pertflag, nactivepert
    ! integer :: writeDelay
    double precision :: t_start, t_finish
    double precision, allocatable :: rtpcn(:, :)

    allocate (rtpcn(numpert, 3))
    rtpcn(:, :) = rtpci(:, :)

    currentDay = ctime/secondsInDay
    if (currentDay .ne. currentDay .or. currentDay .gt. HUGE(currentDay)) then
        print *, "Something wrong, current day is ", currentDay
        stop
    end if
    ! writeDelay = floor(26.5d0*secondsInDay/dt)

    call load_background
    call get_umax

    ! verification utilities (only when the environment variable SDSD_SELFTEST is set)
    call fr_selftest

    ! write initial condition
    if (ischeme == 1) then
        call fr_getGlobDivB(divBfirst)
    else
        call getGlobDivB(divBfirst)
    end if
    if (rank .eq. 0) write (*, '(a,G0.8)') 'Initial RMS of div(B): ', divBfirst
    ! if (rank .eq. 0) print*, "writing initial condition"
    !$acc update host(Q,nablaQs,preUsp)
    call tecplotter3dsetup(NRE)
    call tecplotter3d(NRE)
    call tecplot1

    IF (rank .eq. 0) then
        open (11, file='resid.out', status='unknown')
        write (11, '(a)') 'ITER    Day    Residual_sum    Bx_resid    By_resid    Bz_resid    psi_resid'
        close (11)
        open (13, file='divB.out', status='unknown')
        write (13, '(a)') 'ITER    Day    divB'
        close (13)
        open (14, file='iterTime.out', status='unknown')
        write (14, '(a)') 'ITER    Day    time_per_iter'
        close (14)
        open (16, file='energy.out', status='unknown')
        write (16, '(a)') 'ITER    Day    totE    kE    magE'
        close (16)
        open (17, file='unsignedSurfFlux.out', status='unknown')
        write (17, '(a)') 'ITER    Day    flux'
        close (17)
        open (18, file='newPerturbations.out', status='unknown')
        write (18, '(a)') 'ITER    Day    pertNumber    Theta(deg)    Phi(deg)'
        close (18)
        open (19, file='pickPertTime.out', status='unknown')
        write (19, '(a)') 'ITER    Day    nextPertNH    nextPertSH    maxBpNH    maxBpSH    totalPerts    pertNH    pertSH    totalAvg    avgNH    avgSH'
        close (19)
        write (*, '(a)') 'Start of iterations'
    END IF

    checkstat = 0
    if (rank .eq. 0) t_start = mpi_wtime()
    pertflag = 0

    do while (checkstat /= 1)
        iter = iter + 1

        if (pertflag .eq. 1) call load_background

        nactivepert = 0
        if (ischeme == 1 .and. numpert .gt. 0) call fr_fill_Qvf
        do ipert = 1, numpert
            if (BMRperturbation(ipert, 1) .lt. ROUTLET) then
                ! call PERTURB_FLOW_center_kumar2019(rtpci(ipert, 1), BMRperturbation(ipert, 1:3), rtpcn(ipert, 1:3), dt)
                call PERTURB_FLOW_center_karak2017(rtpci(ipert, 1), BMRperturbation(ipert, 1:3), rtpcn(ipert, 1:3), dt)
                ! call PERTURB_FLOW_center_karak2016(rtpci(ipert, 1), BMRperturbation(ipert, 1:3), rtpcn(ipert, 1:3), dt)
                ! call PERTURB_FLOW_center_miesch2016(rtpci(ipert, 1), BMRperturbation(ipert, 1:3), rtpcn(ipert, 1:3), dt)
                ! call PERTURB_FLOW_center_yeates2013(rtpci(ipert, 1), BMRperturbation(ipert, 1:3), rtpcn(ipert, 1:3), dt)
                call calc_perturb(ipert)
                nactivepert = nactivepert + 1
            end if
        end do

        if (nactivepert .eq. 0) then
            pertflag = 0
        else
            pertflag = 1
        end if

        if (itime .ne. 0) then
            CALL implicit_step
        else
            if (k_stage == 5) CALL FivestageRK
            if (k_stage == 4) CALL FourstageRK
            if (k_stage == 33) CALL RK_S3P3
            if (k_stage == 43) CALL RK_S4P3
            if (k_stage == 53) CALL RK_S5P3
            if (k_stage == 63) CALL RK_S6P3
        end if

        ! sub-iterative divergence cleaning, only when div(B) calls for it
        if (dc_freq .gt. 0) then
            if (mod(iter, dc_freq) == 0) call divclean(1)
        end if

        currentDay = ctime/secondsInDay

        do ipert = 1, numpert
            if (BMRperturbation(ipert, 1) .lt. ROUTLET) then
                BMRperturbation(ipert, 1:3) = rtpcn(ipert, 1:3)
            end if
        end do
        !$acc update device(BMRperturbation)

        if (currentDay .ge. nextBMR_NH .or. currentDay .ge. nextBMR_SH) then
            call BMR_rand
            deallocate (rtpcn)
            allocate (rtpcn(numpert, 1:3))
        end if

        ! Calculate the residual norm
        if (mod(iter, repiter) == 0) then
            call im_refresh
            call report_resid_global(checkstat)
            call bc_report
            call compute_global_integrals
            call compute_surface_integrals

            if (rank .eq. 0) then
                t_finish = mpi_wtime()

                open (14, file='iterTime.out', position='append')
                write (14, *) iter, currentDay, (t_finish - t_start)/real(repiter, kind=kind(0.0d0))
                close (14)

                t_start = mpi_wtime()
            end if

        end if

        CALL MPI_BARRIER(MPI_COMM_WORLD, ierror)

        if (iter >= MAXITER) checkstat = 1
        
        if (mod(ITER, writeiter) .eq. 0) then
            call im_refresh
            !$acc update host(Q,nablaQs,preUsp)!,Etotsp)
            call WRITE_ALL_DATA_PARALLEL    ! Write restart file
            !if(rank.eq.0) call write_spot_restart         ! write file for spot centers

            call tecplotter3dsetup(NRE)
            call tecplotter3d(NRE)
            call tecplot1                   ! Write tecplot file

            if (rank .eq. 0) print *, "Written files at day ", currentDay
        end if

    end do

    ! write final solution
    call im_refresh
    !$acc update host(Q,nablaQs,preUsp)
    call tecplotter3dsetup(NRE)
    call tecplotter3d(NRE)
    call tecplot1
    call WRITE_ALL_DATA_PARALLEL    ! Write restart file
    ! if (rank .eq. 0) call write_spot_restart         ! write file for spot centers

end subroutine ITERATIONS

subroutine FiveStageRk
    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    double precision :: old_time, rdt
    double precision :: a11, a21, a22, a23, a31, a32, a33, a41, &
        a42, a43, a51, a52, a53, a54, a55, a56

    old_time = ctime
    !$acc kernels present(qj0,Q)
    qj0 = Q
    !$acc end kernels

!   stage 1
    a11 = 0.39175222700392d0
    rdt = dt*a11
    ctime = old_time + rdt

    CALL compresid
    !$acc kernels present(qj0,Q,resid)
    Q = qj0 + rdt*resid
    !$acc end kernels

!   stage 2
    a21 = 0.44437049406734d0
    a22 = 0.55562950593266d0
    a23 = 0.36841059262959d0
    rdt = rdt*a22 + a23*dt
    ctime = old_time + rdt

    CALL compresid
    !$acc kernels present(Q,qj0,qj2,resid)
    Q = a21*qj0 + a22*Q + a23*resid*dt
    qj2 = Q
    !$acc end kernels

!   stage 3
    a31 = 0.6201018513854d0
    a32 = 0.3798981486146d0
    a33 = 0.25189177424738d0
    rdt = rdt*a32 + a33*dt
    ctime = old_time + rdt

    CALL compresid
    !$acc kernels present(Q,qj0,resid,qj3)
    Q = a31*qj0 + a32*Q + a33*dt*resid
    qj3 = Q
    !$acc end kernels

!   stage 4
    a41 = 0.17807995410773d0
    a42 = 0.82192004589227d0
    a43 = 0.54497475021237d0
    rdt = rdt*a42 + a43*dt
    ctime = old_time + rdt

    CALL compresid
    !$acc kernels present(Q,qj0,resid,resid0)
    Q = a41*qj0 + a42*Q + a43*dt*resid
    resid0 = resid
    !$acc end kernels

!   stage 5
    a51 = 0.00683325884039d0
    a52 = 0.51723167208978d0
    a53 = 0.12759831133288d0
    a54 = 0.34833675773694d0
    a55 = 0.08460416338212d0
    a56 = 0.22600748319395d0
    ctime = old_time + dt

    CALL compresid
    !$acc kernels present(Q,qj0,qj2,qj3,resid0,resid)
    Q = a51*qj0 + a52*qj2 + a53*qj3 + a54*Q + a55*dt*resid0 + a56*dt*resid
    !$acc end kernels

    return
end subroutine FiveStageRk

! ---------------------------------------------------------------
SUBROUTINE FourStageRk
    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    integer:: mst
    double precision:: ak

    do mst = 1, 4
        ak = 1.d0/FLOAT(5 - mst)

        CALL compresid
        !$acc kernels present(Q,resid)
        Q = Q + ak*2d0*sqrt(2.d0)*dt*resid
        !$acc end kernels
    end do
    ctime = ctime + dt

END SUBROUTINE FourStageRk

subroutine RK_S6P3

    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: ctime0, dt1, dt2, dt3, dt4, dt5
    double precision, parameter :: a40 = 0.476769811285196d0
    double precision, parameter :: a41 = 0.098511733286064d0
    double precision, parameter :: a43 = 0.424718455428740d0
    double precision, parameter :: a62 = 0.155221702560091d0
    double precision, parameter :: a65 = 0.844778297439909d0
    double precision, parameter :: b10 = 0.284220721334261d0
    double precision, parameter :: b21 = 0.284220721334261d0
    double precision, parameter :: b32 = 0.284220721334261d0
    double precision, parameter :: b43 = 0.120713785765930d0
    double precision, parameter :: b54 = 0.284220721334261d0
    double precision, parameter :: b65 = 0.240103497065900d0

    !$acc kernels present(Q,Qk0)
    Qk0 = Q
    !$acc end kernels
    ctime0 = ctime

    !stage 1
    dt1 = b10*dt
    ctime = ctime0 + dt1

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b10*dt*resid
    !$acc end kernels

    !$acc kernels present(Q,Qka)
    Qka = Q
    !$acc end kernels

    !stage 2
    dt2 = dt1 + b21*dt
    ctime = ctime0 + dt2

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b21*dt*resid
    !$acc end kernels

    !$acc kernels present(Q,Qkb)
    Qkb = Q
    !$acc end kernels

    !stage 3
    dt3 = dt2 + b32*dt
    ctime = ctime0 + dt3

    CALL compresid
    !$acc kernels present(Q,Qk0,resid)
    Q = Q + b32*dt*resid
    !$acc end kernels

    !stage 4
    dt4 = a43*dt3 + b43*dt
    ctime = ctime0 + dt4

    CALL compresid
    !$acc kernels present(Q,Qk0,Qka,resid)
    Q = a40*Qk0 + a41*Qka + a43*Q + b43*dt*resid
    !$acc end kernels

    !stage 5
    dt5 = dt4 + b54*dt
    ctime = ctime0 + dt5

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b54*dt*resid
    !$acc end kernels

    !stage 6
    ctime = ctime0 + dt

    CALL compresid
    !$acc kernels present(Q,Qkb,resid)
    Q = a62*Qkb + a65*Q + b65*dt*resid
    !$acc end kernels

end subroutine RK_S6P3

subroutine RK_S5P3

    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: ctime0, dt1, dt2, dt3, dt4
    double precision, parameter :: a30 = 0.355909775063327d0
    double precision, parameter :: a32 = 0.644090224936674d0
    double precision, parameter :: a40 = 0.367933791638137d0
    double precision, parameter :: a43 = 0.632066208361863d0
    double precision, parameter :: a52 = 0.237593836598569d0
    double precision, parameter :: a54 = 0.762406163401431d0
    double precision, parameter :: b10 = 0.377268915331368d0
    double precision, parameter :: b21 = 0.377268915331368d0
    double precision, parameter :: b32 = 0.242995220537396d0
    double precision, parameter :: b43 = 0.238458932846290d0
    double precision, parameter :: b54 = 0.287632146308408d0

    !$acc kernels present(Q,Qk0)
    Qk0 = Q
    !$acc end kernels
    ctime0 = ctime

    !stage 1
    dt1 = b10*dt
    ctime = ctime0 + dt1

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b10*dt*resid
    !$acc end kernels

    !stage 2
    dt2 = dt1 + b21*dt
    ctime = ctime0 + dt2

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b21*dt*resid
    !$acc end kernels

    !$acc kernels present(Q,Qka)
    Qka = Q
    !$acc end kernels

    !stage 3
    dt3 = a32*dt2 + b32*dt
    ctime = ctime0 + dt3

    CALL compresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a30*Qk0 + a32*Q + b32*dt*resid
    !$acc end kernels

    !stage 4
    dt4 = a43*dt3 + b43*dt
    ctime = ctime0 + dt4

    CALL compresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a40*Qk0 + a43*Q + b43*dt*resid
    !$acc end kernels

    !stage 5
    ctime = ctime0 + dt

    CALL compresid
    !$acc kernels present(Q,Qka,resid)
    Q = a52*Qka + a54*Q + b54*dt*resid
    !$acc end kernels

end subroutine RK_S5P3

subroutine RK_S4P3

    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: ctime0, dt1, dt2, dt3
    double precision, parameter :: a30 = 0.666666666666667d0
    double precision, parameter :: a32 = 0.333333333333333d0
    double precision, parameter :: b10 = 0.5d0
    double precision, parameter :: b21 = 0.5d0
    double precision, parameter :: b32 = 0.166666666666667d0
    double precision, parameter :: b43 = 0.5d0

    integer :: ic, is, js, ks, k

    !$acc kernels present(Q,Qk0)
    Qk0 = Q
    !$acc end kernels
    ctime0 = ctime

    !stage 1
    dt1 = b10*dt
    ctime = ctime0 + dt1

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b10*dt*resid
    !$acc end kernels

    !stage 2
    dt2 = dt1 + b21*dt
    ctime = ctime0 + dt2

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b21*dt*resid
    !$acc end kernels

    !stage 3
    dt3 = a32*dt2 + b32*dt
    ctime = ctime0 + dt3

    CALL compresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a30*Qk0 + a32*Q + b32*dt*resid
    !$acc end kernels

    !stage 4
    ctime = ctime0 + dt

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b43*dt*resid
    !$acc end kernels

end subroutine RK_S4P3

subroutine RK_S3P3

    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: ctime0, dt1, dt2
    double precision, parameter :: a20 = 0.75d0
    double precision, parameter :: a21 = 0.25d0
    double precision, parameter :: a30 = 0.333333333333333d0
    double precision, parameter :: a32 = 0.666666666666667d0
    double precision, parameter :: b10 = 1d0
    double precision, parameter :: b21 = 0.25d0
    double precision, parameter :: b32 = 0.666666666666666d0

    !$acc kernels present(Q,Qk0)
    Qk0 = Q
    !$acc end kernels
    ctime0 = ctime

    !stage 1
    dt1 = b10*dt
    ctime = ctime0 + dt1

    CALL compresid
    !$acc kernels present(Q,resid)
    Q = Q + b10*dt*resid
    !$acc end kernels

    !stage 2
    dt2 = a21*dt1 + b21*dt
    ctime = ctime0 + dt2

    CALL compresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a20*Qk0 + a21*Q + b21*dt*resid
    !$acc end kernels

    !stage 3
    ctime = ctime0 + dt

    CALL compresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a30*Qk0 + a32*Q + b32*dt*resid
    !$acc end kernels

end subroutine RK_S3P3

subroutine report_resid_global(checkstat)
    use setup3d
    implicit none
    include 'mpif.h'

    integer, intent(out) :: checkstat
    integer :: ic, is, js, ks
    double precision :: residnorm, residglob, divB, divBglob
    double precision :: bxresid, byresid, bzresid, psiresid
    double precision :: bxresidglob, byresidglob, bzresidglob, psiresidglob

    checkstat = 0

    bxresid = 0d0; byresid = 0d0; bzresid = 0d0; psiresid = 0d0
    !$acc  parallel loop collapse(4) present(resid) async(1) &
    !$acc& copy(bxresid,byresid,bzresid,psiresid) reduction(+:psiresid) &
    !$acc& reduction(+:bxresid) reduction(+:byresid) reduction(+:bzresid)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        bxresid = bxresid + resid(1, is, js, ks, ic)**2
        byresid = byresid + resid(2, is, js, ks, ic)**2
        bzresid = bzresid + resid(3, is, js, ks, ic)**2
        psiresid = psiresid + resid(4, is, js, ks, ic)**2
    end do
    end do
    end do
    end do

    divB = 0.d0
    !$acc parallel loop collapse(4) copy(divB) reduction(+:divB) present(nablaQs) async(2)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        divB = divB + (nablaQs(1, 1, is, js, ks, ic) + &
                       nablaQs(2, 2, is, js, ks, ic) + &
                       nablaQs(3, 3, is, js, ks, ic))**2
    end do
    end do
    end do
    end do
    !$acc wait

    residnorm = bxresid+byresid+bzresid+psiresid
    
    CALL MPI_ALLREDUCE(residnorm, residglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    CALL MPI_ALLREDUCE(bxresid, bxresidglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    CALL MPI_ALLREDUCE(byresid, byresidglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    CALL MPI_ALLREDUCE(bzresid, bzresidglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    CALL MPI_ALLREDUCE(psiresid, psiresidglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    CALL MPI_ALLREDUCE(divB, divBglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)

    residglob = sqrt(residglob/(NCELLGLOB*N*N*N*numv))
    bxresidglob = sqrt(bxresidglob/(NCELLGLOB*N*N*N*numv))
    byresidglob = sqrt(byresidglob/(NCELLGLOB*N*N*N*numv))
    bzresidglob = sqrt(bzresidglob/(NCELLGLOB*N*N*N*numv))
    psiresidglob = sqrt(psiresidglob/(NCELLGLOB*N*N*N*numv))
    divBglob = sqrt(divBglob/(NCELLGLOB*N*N*N))

    if (residglob .ne. residglob) then
        write (*, '(a)') 'resid NaN'
        checkstat = 1
    end if

    if (rank .eq. 0) then
        open (11, file='resid.out', position='append')
        write (11, '(i8,6(4X,G0.16))') iter, currentDay, residglob, &
            bxresidglob, byresidglob, bzresidglob, psiresidglob
        close (11)

        open (12, file='divB.out', position='append')
        write (12, '(i8,2(4X,G0.16))') iter, currentDay, divBglob
        close (12)

        write (*, '(1(a,i8,4X),3(a,G0.8,4X))') 'Iteration: ', iter, 'Day: ', currentDay, &
            'Residual_sum: ', residglob, 'divB: ', divBglob
    end if

end subroutine report_resid_global

