SUBROUTINE init_setup
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: ic, iv, is, js, ks, i, j
    double precision :: xx(3), Xis, Xjs, Xks, MLENGTH
    double precision, allocatable :: xxs(:, :)

    !$acc routine (Coor_transfinite) seq

    allocate (Xs(N), Xf(N + 1))
    allocate (Lmat(N + 1, N), Mmat(N + 1, N))

    CALL setsandpoints(N, Xs, Xf)
    if (ischeme == 1) then
        ! FR with g_DG: Gauss-Legendre solution points (FR-DG equivalence,
        ! Gauss quadrature weights for the mass matrix)
        allocate (frw(N))
        call fr_gauss_legendre(N, Xs, frw)
    end if
    !$acc update device(Xs,Xf)

    CALL computeLandM
    !$acc enter data copyin(Lmat, Mmat)

    allocate (XXsolu(3, N, N, N, NCELL))
    allocate (XXfluxi(3, N + 1, N, N, NCELL))
    allocate (XXfluxj(3, N, N + 1, N, NCELL))
    allocate (XXfluxk(3, N, N, N + 1, NCELL))
    !$acc enter data create(XXsolu,XXfluxi,XXfluxj,XXfluxk)

    allocate (Q(numv, N, N, N, NCELL))
    allocate (resid(numv, N, N, N, NCELL))
    !$acc enter data create(Q,resid)

    allocate (preUsp(3, N, N, N, NCELL))
    allocate (preUifp(3, N + 1, N, N, NCELL))
    allocate (preUjfp(3, N, N + 1, N, NCELL))
    allocate (preUkfp(3, N, N, N + 1, NCELL))
    allocate (divVsp(N, N, N, NCELL))
    !$acc enter data create(preUsp,preUifp,preUjfp,preUkfp,divVsp)

    allocate (etasp(N, N, N, NCELL))
    allocate (etaifp(N + 1, N, N, NCELL))
    allocate (etajfp(N, N + 1, N, NCELL))
    allocate (etakfp(N, N, N + 1, NCELL))
    !$acc enter data create(etasp,etaifp,etajfp,etakfp)

    ! allocate (divBs(N, N, N, NCELL))
    ! allocate (divBfi(N + 1, N, N, NCELL))
    ! allocate (divBfj(N, N + 1, N, NCELL))
    ! allocate (divBfk(N, N, N + 1, NCELL))
    ! !$acc enter data create(divBs, divBfi, divBfj, divBfk)

    allocate (Jac(N, N, N, NCELL))
    allocate (S1(3, 3, N + 1, N, N, NCELL))
    allocate (S2(3, 3, N, N + 1, N, NCELL))
    allocate (S3(3, 3, N, N, N + 1, NCELL))
    !$acc enter data create(Jac,S1,S2,S3)

    if (ischeme /= 1) then
        ! flux-point fluxes are only needed by the spectral difference scheme
        allocate (F1(numv, N + 1, N, N, NCELL))
        allocate (G2(numv, N, N + 1, N, NCELL))
        allocate (H3(numv, N, N, N + 1, NCELL))
        !$acc enter data create(F1,G2,H3)

        allocate (Fv1(numv, N + 1, N, N, NCELL))
        allocate (Gv2(numv, N, N + 1, N, NCELL))
        allocate (Hv3(numv, N, N, N + 1, NCELL))
        !$acc enter data create(Fv1,Gv2,Hv3)
    end if

    allocate (Gfp2Lfp(10, N, N, NFACE))
    allocate (map1(2, N, N, NPROCINT))
    allocate (map2(2, N, N, NCYCREM))
    !$acc enter data create(Gfp2Lfp,map1)

    allocate (nablaQs(numv, 3, N, N, N, NCELL))
    !$acc enter data create(nablaQs)
    if (ischeme /= 1) then
        allocate (nablaQvfi(numv, 3, N + 1, N, N, NCELL))
        allocate (nablaQvfj(numv, 3, N, N + 1, N, NCELL))
        allocate (nablaQvfk(numv, 3, N, N, N + 1, NCELL))
        !$acc enter data create(nablaQvfi,nablaQvfj,nablaQvfk)
    end if
    allocate (Qvfi(numv, N + 1, N, N, NCELL))
    allocate (Qvfj(numv, N, N + 1, N, NCELL))
    allocate (Qvfk(numv, N, N, N + 1, NCELL))
    !$acc enter data create(Qvfi,Qvfj,Qvfk)

    if (k_stage == 5) then
        allocate (qj0(numv, N, N, N, ncell), qj2(numv, N, N, N, ncell), &
                  qj3(numv, N, N, N, ncell), resid0(numv, N, N, N, ncell))
        !$acc enter data create(qj0,qj2,qj3,resid0)
    else
        allocate (Qk0(numv, N, N, N, NCELL), Qka(numv, N, N, N, NCELL), Qkb(numv, N, N, N, NCELL))
        !$acc enter data create(Qk0,Qka,Qkb)
    end if

    allocate (xxs(3, 8))

    ! Solution Points
    !$acc  parallel loop collapse(4) private(xxs) present(XV,YV,ZV,Xs,IVCELL,XXsolu) private(xx) async(1)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            xxs(1, :) = XV(IVCELL(ic, :))
            xxs(2, :) = YV(IVCELL(ic, :))
            xxs(3, :) = ZV(IVCELL(ic, :))

            Xis = Xs(is)
            Xjs = Xs(js)
            Xks = Xs(ks)

            call Coor_transfinite(xxs, Xis, Xjs, Xks, xx)

            XXsolu(1, is, js, ks, ic) = xx(1)
            XXsolu(2, is, js, ks, ic) = xx(2)
            XXsolu(3, is, js, ks, ic) = xx(3)

        end do
        end do
        end do
    end do

    ! i-direction flux points
    !$acc  parallel loop collapse(4) private(xxs) present(XV,YV,ZV,Xs,IVCELL,XXfluxi,Xf) private(xx) async(2)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N + 1

            xxs(1, :) = XV(IVCELL(ic, :))
            xxs(2, :) = YV(IVCELL(ic, :))
            xxs(3, :) = ZV(IVCELL(ic, :))

            Xis = Xf(is)
            Xjs = Xs(js)
            Xks = Xs(ks)

            call Coor_transfinite(xxs, Xis, Xjs, Xks, xx)

            XXfluxi(1, is, js, ks, ic) = xx(1)
            XXfluxi(2, is, js, ks, ic) = xx(2)
            XXfluxi(3, is, js, ks, ic) = xx(3)

        end do
        end do
        end do
    end do

    ! j-direction flux points
    !$acc  parallel loop collapse(4) private(xxs) present(XV,YV,ZV,Xs,IVCELL,XXfluxj,Xf) private(xx) async(3)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N + 1
        do is = 1, N

            xxs(1, :) = XV(IVCELL(ic, :))
            xxs(2, :) = YV(IVCELL(ic, :))
            xxs(3, :) = ZV(IVCELL(ic, :))

            Xis = Xs(is)
            Xjs = Xf(js)
            Xks = Xs(ks)

            call Coor_transfinite(xxs, Xis, Xjs, Xks, xx)

            XXfluxj(1, is, js, ks, ic) = xx(1)
            XXfluxj(2, is, js, ks, ic) = xx(2)
            XXfluxj(3, is, js, ks, ic) = xx(3)

        end do
        end do
        end do
    end do

    ! k-direction flux points
    !$acc  parallel loop collapse(4) private(xxs) present(XV,YV,ZV,Xs,IVCELL,XXfluxk,Xf) private(xx) async(4)
    do ic = 1, NCELL
        do ks = 1, N + 1
        do js = 1, N
        do is = 1, N

            xxs(1, :) = XV(IVCELL(ic, :))
            xxs(2, :) = YV(IVCELL(ic, :))
            xxs(3, :) = ZV(IVCELL(ic, :))

            Xis = Xs(is)
            Xjs = Xs(js)
            Xks = Xf(ks)

            call Coor_transfinite(xxs, Xis, Xjs, Xks, xx)

            XXfluxk(1, is, js, ks, ic) = xx(1)
            XXfluxk(2, is, js, ks, ic) = xx(2)
            XXfluxk(3, is, js, ks, ic) = xx(3)

        end do
        end do
        end do
    end do
    deallocate (xxs)
    !$acc wait

    call MAPFPOINT
    !$acc update host(Gfp2Lfp)

    call MAPPROCINT
    !$acc update device(map1)

    call calcjacob_transfinite
    !$acc wait

    if (ischeme == 1) call fr_setup

    call BMR_init_rand
    !call BMR_init

    if (restart == 0) then
        call SETINITIALCOND
    else
        if (restart_ord == N .and. .not. (ischeme == 1 .and. restart_sdpts == 1)) then
            CALL READ_ALL_DATA_BINARY
        else
            ! the restart file holds another order and/or another set of
            ! solution points: interpolate.  SD files use the Chebyshev-Gauss
            ! points, FR files the Gauss-Legendre points.
            allocate (Xs_r(restart_ord), Xf_r(restart_ord + 1))
            CALL setsandpoints(restart_ord, Xs_r, Xf_r)
            if (ischeme == 1 .and. restart_sdpts /= 1) then
                allocate (xxs(restart_ord, 1))
                call fr_gauss_legendre(restart_ord, Xs_r, xxs(:, 1))
                deallocate (xxs)
            end if
            CALL READ_ALL_DATA_BINARY_DIFF
            deallocate (Xs_r, Xf_r)
        end if
        !call BMR_restart
        ! call BMR_init_rand
        !$acc update device(Q)
    end if
    !$acc wait

    !! Gauss integration
    call compute_Gauss_integral_coefficient
    call calcjacob_gauss_integral
    call calcjacob_gauss_integral_surface

    call get_background_flow_karak2017
    ! call get_background_flow_karak2016
    ! call get_background_flow_yeates2013
    ! call get_background_flow_kumar2019
    ! call get_background_flow_miesch2016

    ! call calc_perturb_mem

END SUBROUTINE init_setup

subroutine get_umax

    use setup3d
    implicit none
    include 'mpif.h'

    integer :: ifinter, nfp, mfp, iface, icleft, icright
    integer :: faml, famr, ifpl, jfpl, kfpl, ifpr, jfpr, kfpr, ic
    double precision :: Ufl(3), Ufr(3), umaxtmp

    integer :: MLENGTH, mfprm, nfprm, M, IB, I, bndOnProc, k
    integer :: REQHANDLE(NPROCCOMM), ISTAT(MPI_STATUS_SIZE, NPROCCOMM)
    integer :: tag, source, dest, ivar
    double precision, dimension(:), allocatable :: temp
    double precision, allocatable :: RBUFC(:, :), Uflc(:, :, :, :), Ufrc(:, :, :, :)

    umax = 0d0

    ! find max velocity over each processor
    !$acc parallel loop collapse(3) private(Ufl,Ufr) present(IBFINTER,IF2C,Gfp2Lfp,preUifp,preUjfp,preUkfp)
    do ifinter = 1, NINTER
        do nfp = 1, N
            do mfp = 1, N

                iface = IBFINTER(ifinter)
                icleft = IF2C(iface, 1)
                icright = IF2C(iface, 2)

                faml = Gfp2Lfp(3, mfp, nfp, iface)
                famr = Gfp2Lfp(4, mfp, nfp, iface)
                ifpl = Gfp2Lfp(5, mfp, nfp, iface)
                jfpl = Gfp2Lfp(6, mfp, nfp, iface)
                kfpl = Gfp2Lfp(7, mfp, nfp, iface)

                ic = icleft

                Ufl(1:3) = 0.0d0

                if (faml == 1) then
                    Ufl(1:3) = preUifp(1:3, ifpl, jfpl, kfpl, ic)
                else if (faml == 2) then
                    Ufl(1:3) = preUjfp(1:3, ifpl, jfpl, kfpl, ic)
                else
                    Ufl(1:3) = preUkfp(1:3, ifpl, jfpl, kfpl, ic)
                end if

                ifpr = Gfp2Lfp(8, mfp, nfp, iface)
                jfpr = Gfp2Lfp(9, mfp, nfp, iface)
                kfpr = Gfp2Lfp(10, mfp, nfp, iface)

                ic = icright

                Ufr(1:3) = 0.0d0

                if (famr == 1) then
                    Ufr(1:3) = preUifp(1:3, ifpr, jfpr, kfpr, ic)
                else if (famr == 2) then
                    Ufr(1:3) = preUjfp(1:3, ifpr, jfpr, kfpr, ic)
                else
                    Ufr(1:3) = preUkfp(1:3, ifpr, jfpr, kfpr, ic)
                end if

                umaxtmp = 0.5d0*abs(sqrt(Ufl(1)**2 + Ufl(2)**2 + Ufl(3)**2) + &
                                    sqrt(Ufr(1)**2 + Ufr(2)**2 + Ufr(3)**2))

                if (umaxtmp .gt. umax) then
                    umax = umaxtmp
                end if

            end do
        end do
    end do

    ! if velocity between processors is greater, use that instead
    MLENGTH = N*N*3

    allocate (temp(MLENGTH*MAXPROCINT), RBUFC(MLENGTH*MAXPROCINT, NPROCCOMM))
    allocate (Uflc(3, N, N, NPROCINT), Ufrc(3, N, N, NPROCINT))
    !$acc enter data create(temp,RBUFC,Uflc,Ufrc)

    !$acc host_data use_device(RBUFC)
    do I = 1, NPROCCOMM
        TAG = IBFPROC(COMMWITHIB(I))
        SOURCE = COMMWITH(I)

        CALL MPI_IRECV(RBUFC(1, I), MLENGTH*NPROCINTPERPROC(SOURCE), MPI_DOUBLE_PRECISION, SOURCE, TAG, &
                       MPI_COMM_WORLD, REQHANDLE(I), IERROR)
    end do
    !$acc end host_data

    do I = 1, NPROCCOMM
        !$acc  parallel loop collapse(3) present(Uflc,preUifp,preUjfp,preUkfp,temp) &
        !$acc& private(Ufl) present(IBFPROC,IF2C,Gfp2Lfp,COMMWITHIB,COMMWITH,NPROCINTPERPROC)
        do IB = 1, MAXPROCINT
            do nfp = 1, N
            do mfp = 1, N

                if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

                M = 1 + (IB - 1)*N*N*3 + (nfp - 1)*N*3 + (mfp - 1)*3

                bndOnProc = COMMWITHIB(I) - 1 + IB
                K = IBFPROC(bndOnProc)
                ic = IF2C(K, 1)

                faml = Gfp2Lfp(3, mfp, nfp, K)

                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)

                Uflc(1:3, mfp, nfp, bndOnProc) = 0.0d0

                if (faml == 1) then
                    Ufl(1:3) = preUifp(1:3, ifpl, jfpl, kfpl, ic)
                else if (faml == 2) then
                    Ufl(1:3) = preUjfp(1:3, ifpl, jfpl, kfpl, ic)
                else
                    Ufl(1:3) = preUkfp(1:3, ifpl, jfpl, kfpl, ic)
                end if

                do ivar = 1, 3
                    temp(M + ivar - 1) = Uflc(ivar, mfp, nfp, bndOnProc)
                end do

            end do  ! do loop over points on interface
            end do  ! do loop over points on interface

        end do  ! do loop over processor interface faces

        !$acc host_data use_device(temp)
        TAG = PROCINT2F_PROC(COMMWITHIB(I))
        DEST = COMMWITH(I)

        CALL MPI_SEND(temp(1), MLENGTH*NPROCINTPERPROC(DEST), MPI_DOUBLE_PRECISION, DEST, TAG, &
                      MPI_COMM_WORLD, IERROR)
        !$acc end host_data

    end do  ! do loop over communicating processors

    CALL MPI_WAITALL(NPROCCOMM, REQHANDLE, ISTAT, IERROR)

    !$acc  parallel loop collapse(4) present(map1,Ufrc,RBUFC,NPROCINTPERPROC,COMMWITH,COMMWITHIB)
    do I = 1, NPROCCOMM
    do IB = 1, MAXPROCINT
        do nfprm = 1, N
        do mfprm = 1, N

            if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

            M = 1 + (IB - 1)*N*N*3 + (nfprm - 1)*N*3 + (mfprm - 1)*3

            k = COMMWITHIB(I) - 1 + IB

            mfp = map1(1, mfprm, nfprm, k)
            nfp = map1(2, mfprm, nfprm, k)

            do ivar = 1, 3
                Ufrc(ivar, mfp, nfp, k) = RBUFC(M + ivar - 1, I)
            end do

        end do
        end do
    end do
    end do

    !$acc  parallel loop collapse(3) present(IBFPROC,IF2C,Gfp2Lfp,Uflc,Ufrc) private(Ufl,Ufr)
    do IB = 1, NPROCINT
        do nfp = 1, N
        do mfp = 1, N

            K = IBFPROC(IB)
            ic = IF2C(K, 1)
            icright = IF2C(K, 2)

            faml = Gfp2Lfp(3, mfp, nfp, K)

            ifpl = Gfp2Lfp(5, mfp, nfp, K)
            jfpl = Gfp2Lfp(6, mfp, nfp, K)
            kfpl = Gfp2Lfp(7, mfp, nfp, K)

            Ufl(1:3) = Uflc(1:3, mfp, nfp, IB)
            Ufr(1:3) = Ufrc(1:3, mfp, nfp, IB)

            umaxtmp = 0.5d0*abs(sqrt(Ufl(1)**2 + Ufl(2)**2 + Ufl(3)**2) + &
                                sqrt(Ufr(1)**2 + Ufr(2)**2 + Ufr(3)**2))

            if (umaxtmp .gt. umax) then
                umax = umaxtmp
            end if

        end do  ! do loop over points on interface
        end do  ! do loop over points on interface
    end do  ! do loop over processor interface faces

    !$acc exit data delete(temp,RBUFC)
    !$acc exit data delete(Uflc,Ufrc)
    deallocate (temp, RBUFC)
    deallocate (Uflc, Ufrc)

    CALL MPI_ALLREDUCE(umax, umax_g, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERROR)
    !$acc update device(umax_g)

end subroutine get_umax

SUBROUTINE setsandpoints(np, Xs_tmp, Xf_tmp)
    use setup3d, only: pi
    IMPLICIT NONE

    INTEGER :: i
    INTEGER, INTENT(IN) :: np
    DOUBLE PRECISION, INTENT(OUT) :: Xs_tmp(np), Xf_tmp(np + 1)

    DO i = 1, np
        Xs_tmp(i) = 0.5D0*(1.0D0 - cos(dble(2*i - 1)*pi/(2*dble(np))))
    END DO

    if (np == 1) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = 1.d0
    else if (np == 2) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = 0.5d0
        Xf_tmp(3) = 1.d0
    else if (np == 3) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = (1.d0 - dsqrt(3.d0)/3.d0)/2.d0
        Xf_tmp(3) = (1.d0 + dsqrt(3.d0)/3.d0)/2.d0
        Xf_tmp(4) = 1.d0
    else if (np == 4) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = (1.d0 - dsqrt(15.d0)/5.d0)/2.d0
        Xf_tmp(3) = 0.5d0
        Xf_tmp(4) = (1.d0 + dsqrt(15.d0)/5.d0)/2.d0
        Xf_tmp(5) = 1.d0
    else if (np == 5) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = (1.d0 - dsqrt(525.d0 + 70.d0*dsqrt(30.d0))/35.d0)/2.d0
        Xf_tmp(3) = (1.d0 - dsqrt(525.d0 - 70.d0*dsqrt(30.d0))/35.d0)/2.d0
        Xf_tmp(4) = (1.d0 + dsqrt(525.d0 - 70.d0*dsqrt(30.d0))/35.d0)/2.d0
        Xf_tmp(5) = (1.d0 + dsqrt(525.d0 + 70.d0*dsqrt(30.d0))/35.d0)/2.d0
        Xf_tmp(6) = 1.d0
    else if (np == 6) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = (1.-dsqrt(245.d0 + 14.d0*dsqrt(70.d0))/21.d0)/2.d0
        Xf_tmp(3) = (1.-dsqrt(245.d0 - 14.d0*dsqrt(70.d0))/21.d0)/2.d0
        Xf_tmp(4) = 0.5d0
        Xf_tmp(5) = (1.+dsqrt(245.d0 - 14.d0*dsqrt(70.d0))/21.d0)/2.d0
        Xf_tmp(6) = (1.+dsqrt(245.d0 + 14.d0*dsqrt(70.d0))/21.d0)/2.d0
        Xf_tmp(7) = 1.d0
    else if (np == 7) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = (1.d0 - 0.932469514203d0)/2.d0
        Xf_tmp(3) = (1.d0 - 0.661209386466d0)/2.d0
        Xf_tmp(4) = (1.d0 - 0.238619186083d0)/2.d0
        Xf_tmp(5) = (1.d0 + 0.238619186083d0)/2.d0
        Xf_tmp(6) = (1.d0 + 0.661209386466d0)/2.d0
        Xf_tmp(7) = (1.d0 + 0.932469514203d0)/2.d0
        Xf_tmp(8) = 1.d0
    else if (np == 8) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = (1.d0 - 0.949107912343d0)/2.d0
        Xf_tmp(3) = (1.d0 - 0.741531185599d0)/2.d0
        Xf_tmp(4) = (1.d0 - 0.405845151377d0)/2.d0
        Xf_tmp(5) = 0.5d0
        Xf_tmp(6) = (1.d0 + 0.405845151377d0)/2.d0
        Xf_tmp(7) = (1.d0 + 0.741531185599d0)/2.d0
        Xf_tmp(8) = (1.d0 + 0.949107912343d0)/2.d0
        Xf_tmp(9) = 1.d0
    else if (np == 9) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = (1.d0 - 0.960289856498d0)/2.d0
        Xf_tmp(3) = (1.d0 - 0.796666477414d0)/2.d0
        Xf_tmp(4) = (1.d0 - 0.525532409916d0)/2.d0
        Xf_tmp(5) = (1.d0 - 0.183434642496d0)/2.d0
        Xf_tmp(6) = (1.d0 + 0.183434642496d0)/2.d0
        Xf_tmp(7) = (1.d0 + 0.525532409916d0)/2.d0
        Xf_tmp(8) = (1.d0 + 0.796666477414d0)/2.d0
        Xf_tmp(9) = (1.d0 + 0.960289856498d0)/2.d0
        Xf_tmp(10) = 1.d0
    else if (np == 10) then
        Xf_tmp(1) = 0.d0
        Xf_tmp(2) = (1.d0 - 0.968160239508d0)/2.d0
        Xf_tmp(3) = (1.d0 - 0.836031107327d0)/2.d0
        Xf_tmp(4) = (1.d0 - 0.613371432701d0)/2.d0
        Xf_tmp(5) = (1.d0 - 0.324253423404d0)/2.d0
        Xf_tmp(6) = 0.5d0
        Xf_tmp(7) = (1.d0 + 0.324253423404d0)/2.d0
        Xf_tmp(8) = (1.d0 + 0.613371432701d0)/2.d0
        Xf_tmp(9) = (1.d0 + 0.836031107327d0)/2.d0
        Xf_tmp(10) = (1.d0 + 0.968160239508d0)/2.d0
        Xf_tmp(11) = 1.d0
    end if

END SUBROUTINE setsandpoints

SUBROUTINE computeLandM

    use setup3d
    IMPLICIT NONE

    integer :: np
    integer :: is, ifp, s, k, js
    double precision :: hhval
    double precision :: num, den, xval, sum

    np = N

    do ifp = 1, np + 1
        do is = 1, np
            Lmat(ifp, is) = hhval(is, Xf(ifp))
        end do
    end do

    do ifp = 1, np + 1
        do is = 1, np

            xval = Xs(is)
            sum = 0.0d0
            do k = 1, np + 1
                if (k /= ifp) then
                    num = 1.0d0
                    den = 1.0d0
                    do s = 1, np + 1
                    if (s /= ifp .and. s /= k) then
                        num = num*(xval - Xf(s))
                    end if
                    if (s /= ifp) then
                        den = den*(Xf(ifp) - Xf(s))
                    end if

                    end do

                    sum = sum + num/den
                end if
            end do  ! end of loop over k

            Mmat(ifp, is) = sum

        end do
    end do

    ! write(*,*) "Lmat"
    ! do ifp=1,np+1
    !   write(*,*) (Lmat(ifp,is), is=1,np)
    ! end do

    ! write(*,*) "Mmat"
    ! do ifp=1,np+1
    !   write(*,*) (Mmat(ifp,is), is=1,np)
    ! end do

    ! write (*,*) 'N=', np, 'Lmat and Mmat is generated'

END SUBROUTINE computeLandM

