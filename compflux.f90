SUBROUTINE compflux

    use setup3d

    IMPLICIT NONE
    include 'mpif.h'

    integer :: ic, ifp, jfp, kfp, sp
    double precision, dimension(numv) :: Qf, Qs, F, G, H, Qv, Fv, Gv, Hv, Qf2, Qf3
    double precision, dimension(3) :: preU
    double precision :: nablaQ(numv, 3), etause, magnorm
    double precision :: normf(3), nx, ny, nz, divBf
    integer :: mfp, nfp, ifn, sign_r, iface, ifpl, jfpl, kfpl, faml

    !$acc routine (getIfluxvectors) seq
    !$acc routine (getVfluxvectors) seq
    !$acc routine (getVfluxvectors_pc) seq
    !$acc routine (getVfluxvectors_pr) seq

    !$acc  parallel loop collapse(4) present(Lmat,Q,S1,F1,Qvfi,preUifp) &
    !$acc& private (Qf,Qs,F,G,H,preU) async(1)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 1, N
        do ifp = 2, N

            preU(:) = preUifp(:, ifp, jfp, kfp, ic)

            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, sp, jfp, kfp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(ifp, sp)
            end do
            Qvfi(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
            CALL getIfluxvectors(preU, Qf, F, G, H)
            F1(1:numv, ifp, jfp, kfp, ic) = F(1:numv)*S1(1, 1, ifp, jfp, kfp, ic) &
                                            + G(1:numv)*S1(1, 2, ifp, jfp, kfp, ic) &
                                            + H(1:numv)*S1(1, 3, ifp, jfp, kfp, ic)
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) present(Lmat,Q,S2,G2,Qvfj,preUjfp) &
    !$acc& private (Qf,Qs,F,G,H,preU) async(2)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 2, N
        do ifp = 1, N

            preU(:) = preUjfp(:, ifp, jfp, kfp, ic)

            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, ifp, sp, kfp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(jfp, sp)
            end do
            Qvfj(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
            call getIfluxvectors(preU, Qf, F, G, H)
            G2(1:numv, ifp, jfp, kfp, ic) = F(1:numv)*S2(2, 1, ifp, jfp, kfp, ic) &
                                            + G(1:numv)*S2(2, 2, ifp, jfp, kfp, ic) &
                                            + H(1:numv)*S2(2, 3, ifp, jfp, kfp, ic)
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) present(Lmat,Q,S3,H3,Qvfk,preUkfp) &
    !$acc& private (Qf,Qs,F,G,H,preU) async(3)
    do ic = 1, NCELL
        do kfp = 2, N
        do jfp = 1, N
        do ifp = 1, N

            preU(:) = preUkfp(:, ifp, jfp, kfp, ic)

            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, ifp, jfp, sp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(kfp, sp)
            end do
            Qvfk(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
            call getIfluxvectors(preU, Qf, F, G, H)
            H3(1:numv, ifp, jfp, kfp, ic) = F(1:numv)*S3(3, 1, ifp, jfp, kfp, ic) &
                                            + G(1:numv)*S3(3, 2, ifp, jfp, kfp, ic) &
                                            + H(1:numv)*S3(3, 3, ifp, jfp, kfp, ic)
        end do
        end do
        end do
    end do
    !$acc wait

    call interfaceflux

    call procintflux

    call BCflux

!!! Diffusion calculation below

    call nablaQsp

    !$acc parallel loop collapse(4) private(Qf,Qf2,Qf3) present(Lmat,nablaQs,nablaQvfi) async(1)
    do ic = 1, NCELL
        ! Family i
        do kfp = 1, N
        do jfp = 1, N
        do ifp = 2, N ! for interior flux points only
            Qf(1:numv) = 0.d0
            Qf2(1:numv) = 0.d0
            Qf3(1:numv) = 0.d0

            do sp = 1, N
                Qf(1:numv) = Qf(1:numv) + nablaQs(1:numv, 1, sp, jfp, kfp, ic)*Lmat(ifp, sp)
                Qf2(1:numv) = Qf2(1:numv) + nablaQs(1:numv, 2, sp, jfp, kfp, ic)*Lmat(ifp, sp)
                Qf3(1:numv) = Qf3(1:numv) + nablaQs(1:numv, 3, sp, jfp, kfp, ic)*Lmat(ifp, sp)
            end do

            nablaQvfi(1:numv, 1, ifp, jfp, kfp, ic) = Qf(1:numv)
            nablaQvfi(1:numv, 2, ifp, jfp, kfp, ic) = Qf2(1:numv)
            nablaQvfi(1:numv, 3, ifp, jfp, kfp, ic) = Qf3(1:numv)

        end do
        end do
        end do
    end do

    !$acc parallel loop collapse(4) private(Qf,Qf2,Qf3) present(Lmat,nablaQs,nablaQvfj) async(2)
    do ic = 1, NCELL
        ! Family j
        do kfp = 1, N
        do jfp = 2, N
        do ifp = 1, N
            Qf(1:numv) = 0.d0
            Qf2(1:numv) = 0.d0
            Qf3(1:numv) = 0.d0

            do sp = 1, N
                Qf(1:numv) = Qf(1:numv) + nablaQs(1:numv, 1, ifp, sp, kfp, ic)*Lmat(jfp, sp)
                Qf2(1:numv) = Qf2(1:numv) + nablaQs(1:numv, 2, ifp, sp, kfp, ic)*Lmat(jfp, sp)
                Qf3(1:numv) = Qf3(1:numv) + nablaQs(1:numv, 3, ifp, sp, kfp, ic)*Lmat(jfp, sp)
            end do

            nablaQvfj(1:numv, 1, ifp, jfp, kfp, ic) = Qf(1:numv)
            nablaQvfj(1:numv, 2, ifp, jfp, kfp, ic) = Qf2(1:numv)
            nablaQvfj(1:numv, 3, ifp, jfp, kfp, ic) = Qf3(1:numv)

        end do
        end do
        end do
    end do

    !$acc parallel loop collapse(4) private(Qf,Qf2,Qf3) present(Lmat,nablaQs,nablaQvfk) async(3)
    do ic = 1, NCELL
        ! Family k
        do kfp = 2, N
        do jfp = 1, N
        do ifp = 1, N
            Qf(1:numv) = 0.d0
            Qf2(1:numv) = 0.d0
            Qf3(1:numv) = 0.d0
            do sp = 1, N
                Qf(1:numv) = Qf(1:numv) + nablaQs(1:numv, 1, ifp, jfp, sp, ic)*Lmat(kfp, sp)
                Qf2(1:numv) = Qf2(1:numv) + nablaQs(1:numv, 2, ifp, jfp, sp, ic)*Lmat(kfp, sp)
                Qf3(1:numv) = Qf3(1:numv) + nablaQs(1:numv, 3, ifp, jfp, sp, ic)*Lmat(kfp, sp)
            end do
            nablaQvfk(1:numv, 1, ifp, jfp, kfp, ic) = Qf(1:numv)
            nablaQvfk(1:numv, 2, ifp, jfp, kfp, ic) = Qf2(1:numv)
            nablaQvfk(1:numv, 3, ifp, jfp, kfp, ic) = Qf3(1:numv)
        end do
        end do
        end do
    end do
    !$acc wait

    call interfaceVISflux

    call procintVISflux

    call BCvisflux

    !$acc  parallel loop collapse(4) present(Qvfi,nablaQvfi,etaifp) &
    !$acc& present(radCfi,S1,Fv1) private(Qv,nablaQ,Fv,Gv,Hv) async(1)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 1, N
        do ifp = 1, N + 1
            nablaQ(1:numv, 1) = nablaQvfi(1:numv, 1, ifp, jfp, kfp, ic)
            nablaQ(1:numv, 2) = nablaQvfi(1:numv, 2, ifp, jfp, kfp, ic)
            nablaQ(1:numv, 3) = nablaQvfi(1:numv, 3, ifp, jfp, kfp, ic)
            etause = etaifp(ifp, jfp, kfp, ic)
            call getVfluxvectors(nablaQ, Fv, Gv, Hv, etause)
            Fv1(1:numv, ifp, jfp, kfp, ic) = Fv(1:numv)*S1(1, 1, ifp, jfp, kfp, ic) &
                                             + Gv(1:numv)*S1(1, 2, ifp, jfp, kfp, ic) &
                                             + Hv(1:numv)*S1(1, 3, ifp, jfp, kfp, ic)

        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) present(Qvfj,nablaQvfj,etajfp) &
    !$acc& present(radCfj,S2,Gv2) private(Qv,nablaQ,Fv,Gv,Hv) async(2)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 1, N + 1
        do ifp = 1, N
            nablaQ(1:numv, 1) = nablaQvfj(1:numv, 1, ifp, jfp, kfp, ic)
            nablaQ(1:numv, 2) = nablaQvfj(1:numv, 2, ifp, jfp, kfp, ic)
            nablaQ(1:numv, 3) = nablaQvfj(1:numv, 3, ifp, jfp, kfp, ic)
            etause = etajfp(ifp, jfp, kfp, ic)
            call getVfluxvectors(nablaQ, Fv, Gv, Hv, etause)
            Gv2(1:numv, ifp, jfp, kfp, ic) = Fv(1:numv)*S2(2, 1, ifp, jfp, kfp, ic) &
                                             + Gv(1:numv)*S2(2, 2, ifp, jfp, kfp, ic) &
                                             + Hv(1:numv)*S2(2, 3, ifp, jfp, kfp, ic)
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) present(Qvfk,nablaQvfk,etakfp) &
    !$acc& present(radCfk,S3,Hv3) private(Qv,nablaQ,Fv,Gv,Hv) async(3)
    do ic = 1, NCELL
        do kfp = 1, N + 1
        do jfp = 1, N
        do ifp = 1, N
            nablaQ(1:numv, 1) = nablaQvfk(1:numv, 1, ifp, jfp, kfp, ic)
            nablaQ(1:numv, 2) = nablaQvfk(1:numv, 2, ifp, jfp, kfp, ic)
            nablaQ(1:numv, 3) = nablaQvfk(1:numv, 3, ifp, jfp, kfp, ic)
            etause = etakfp(ifp, jfp, kfp, ic)
            call getVfluxvectors(nablaQ, Fv, Gv, Hv, etause)
            Hv3(1:numv, ifp, jfp, kfp, ic) = Fv(1:numv)*S3(3, 1, ifp, jfp, kfp, ic) &
                                             + Gv(1:numv)*S3(3, 2, ifp, jfp, kfp, ic) &
                                             + Hv(1:numv)*S3(3, 3, ifp, jfp, kfp, ic)
        end do
        end do
        end do
    end do
    !$acc wait

    !$acc  parallel loop collapse(3) private(Qv,nablaQ,normf,Fv,Gv,Hv) async(1) &
    !$acc& present(IBFINL,IF2C,Gfp2Lfp,S1,S2,S3,Fv1,Gv2,Hv3,etaifp,etajfp,etakfp) &
    !$acc& present(nablaQvfi,nablaQvfj,nablaQvfk) private(faml,ifpl,jfpl,kfpl) &
    !$acc& private(sign_r,nx,ny,nz,magnorm)
    DO ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            sign_r = 1

            if (faml == 1) then
                if (ifpl == 1) sign_r = -1
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)

            elseif (faml == 2) then
                if (jfpl == 1) sign_r = -1
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)

            elseif (faml == 3) then
                if (kfpl == 1) sign_r = -1
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)

            end if

            magnorm = sqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

            nx = -normf(1)/magnorm*sign_r
            ny = -normf(2)/magnorm*sign_r
            nz = -normf(3)/magnorm*sign_r

            if (faml == 1) then
                nablaQ(1:numv, 1) = nablaQvfi(1:numv, 1, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 2) = nablaQvfi(1:numv, 2, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 3) = nablaQvfi(1:numv, 3, ifpl, jfpl, kfpl, ic)
                etause = etaifp(ifpl, jfpl, kfpl, ic)
                !call getVfluxvectors(Qv, nablaQ, Fv, Gv, Hv, etause)
                call getVfluxvectors_pc(nablaQ, Fv, Gv, Hv, nx, ny, nz, etause)
                Fv1(1:numv, ifpl, jfpl, kfpl, ic) = Fv(1:numv)*S1(1, 1, ifpl, jfpl, kfpl, ic) &
                                                    + Gv(1:numv)*S1(1, 2, ifpl, jfpl, kfpl, ic) &
                                                    + Hv(1:numv)*S1(1, 3, ifpl, jfpl, kfpl, ic)

            else if (faml == 2) then
                nablaQ(1:numv, 1) = nablaQvfj(1:numv, 1, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 2) = nablaQvfj(1:numv, 2, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 3) = nablaQvfj(1:numv, 3, ifpl, jfpl, kfpl, ic)
                etause = etajfp(ifpl, jfpl, kfpl, ic)
                !call getVfluxvectors(Qv, nablaQ, Fv, Gv, Hv, etause)
                call getVfluxvectors_pc(nablaQ, Fv, Gv, Hv, nx, ny, nz, etause)
                Gv2(1:numv, ifpl, jfpl, kfpl, ic) = Fv(1:numv)*S2(2, 1, ifpl, jfpl, kfpl, ic) &
                                                    + Gv(1:numv)*S2(2, 2, ifpl, jfpl, kfpl, ic) &
                                                    + Hv(1:numv)*S2(2, 3, ifpl, jfpl, kfpl, ic)
            else
                nablaQ(1:numv, 1) = nablaQvfk(1:numv, 1, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 2) = nablaQvfk(1:numv, 2, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 3) = nablaQvfk(1:numv, 3, ifpl, jfpl, kfpl, ic)
                etause = etakfp(ifpl, jfpl, kfpl, ic)
                !call getVfluxvectors(Qv, nablaQ, Fv, Gv, Hv, etause)
                call getVfluxvectors_pc(nablaQ, Fv, Gv, Hv, nx, ny, nz, etause)
                Hv3(1:numv, ifpl, jfpl, kfpl, ic) = Fv(1:numv)*S3(3, 1, ifpl, jfpl, kfpl, ic) &
                                                    + Gv(1:numv)*S3(3, 2, ifpl, jfpl, kfpl, ic) &
                                                    + Hv(1:numv)*S3(3, 3, ifpl, jfpl, kfpl, ic)
            end if
        end do
        end do

    END DO

    !$acc parallel loop collapse(3) private(Qv,nablaQ,normf,Fv,Gv,Hv) async(2) &
    !$acc& present(IBFOUT,IF2C,Gfp2Lfp,S1,S2,S3,Fv1,Gv2,Hv3,etaifp,etajfp,etakfp) &
    !$acc& present(nablaQvfi,nablaQvfj,nablaQvfk) private(faml,ifpl,jfpl,kfpl) &
    !$acc& private(sign_r,nx,ny,nz,magnorm)
    DO ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            sign_r = 1

            if (faml == 1) then
                if (ifpl == 1) sign_r = -1
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)

            elseif (faml == 2) then
                if (jfpl == 1) sign_r = -1
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)

            elseif (faml == 3) then
                if (kfpl == 1) sign_r = -1
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)

            end if

            magnorm = sqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

            nx = -normf(1)/magnorm*sign_r
            ny = -normf(2)/magnorm*sign_r
            nz = -normf(3)/magnorm*sign_r

            if (faml == 1) then
                nablaQ(1:numv, 1) = nablaQvfi(1:numv, 1, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 2) = nablaQvfi(1:numv, 2, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 3) = nablaQvfi(1:numv, 3, ifpl, jfpl, kfpl, ic)
                etause = etaifp(ifpl, jfpl, kfpl, ic)
                !call getVfluxvectors(Qv, nablaQ, Fv, Gv, Hv, etause)
                call getVfluxvectors_pr(nablaQ, Fv, Gv, Hv, nx, ny, nz, etause)
                Fv1(1:numv, ifpl, jfpl, kfpl, ic) = Fv(1:numv)*S1(1, 1, ifpl, jfpl, kfpl, ic) &
                                                    + Gv(1:numv)*S1(1, 2, ifpl, jfpl, kfpl, ic) &
                                                    + Hv(1:numv)*S1(1, 3, ifpl, jfpl, kfpl, ic)

            else if (faml == 2) then
                nablaQ(1:numv, 1) = nablaQvfj(1:numv, 1, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 2) = nablaQvfj(1:numv, 2, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 3) = nablaQvfj(1:numv, 3, ifpl, jfpl, kfpl, ic)
                etause = etajfp(ifpl, jfpl, kfpl, ic)
                !call getVfluxvectors(Qv, nablaQ, Fv, Gv, Hv, etause)
                call getVfluxvectors_pr(nablaQ, Fv, Gv, Hv, nx, ny, nz, etause)
                Gv2(1:numv, ifpl, jfpl, kfpl, ic) = Fv(1:numv)*S2(2, 1, ifpl, jfpl, kfpl, ic) &
                                                    + Gv(1:numv)*S2(2, 2, ifpl, jfpl, kfpl, ic) &
                                                    + Hv(1:numv)*S2(2, 3, ifpl, jfpl, kfpl, ic)
            else
                nablaQ(1:numv, 1) = nablaQvfk(1:numv, 1, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 2) = nablaQvfk(1:numv, 2, ifpl, jfpl, kfpl, ic)
                nablaQ(1:numv, 3) = nablaQvfk(1:numv, 3, ifpl, jfpl, kfpl, ic)
                etause = etakfp(ifpl, jfpl, kfpl, ic)
                !call getVfluxvectors(Qv, nablaQ, Fv, Gv, Hv, etause)
                call getVfluxvectors_pr(nablaQ, Fv, Gv, Hv, nx, ny, nz, etause)
                Hv3(1:numv, ifpl, jfpl, kfpl, ic) = Fv(1:numv)*S3(3, 1, ifpl, jfpl, kfpl, ic) &
                                                    + Gv(1:numv)*S3(3, 2, ifpl, jfpl, kfpl, ic) &
                                                    + Hv(1:numv)*S3(3, 3, ifpl, jfpl, kfpl, ic)
            end if
        end do
        end do

    END DO
    !$acc wait

END SUBROUTINE compflux

subroutine getGlobDivB(divBout)

    ! Updates nablaQs and returns a global average of divB on all solution points

    use setup3d
    implicit none
    include 'mpif.h'

    double precision, intent(out) :: divBout
    double precision :: divBloc, divBglob

    integer :: ic, is, js, ks, ifp, jfp, kfp, sp
    integer :: ifinter, nfp, mfp, ifn, i, ib, m, k, iface, icleft, icright
    integer :: faml, famr, ifpl, jfpl, kfpl, ifpr, jfpr, kfpr

    double precision, dimension(numv) :: Qf, Qs, Qfl, Qfr
    double precision :: normf(3), magnorm, nx, ny, nz, Bx, By, Bz, Bn

    integer :: MLENGTH, tag, source, nfprm, mfprm, ivar, dest, bndonproc
    INTEGER :: REQHANDLE(NPROCCOMM), ISTAT(MPI_STATUS_SIZE, NPROCCOMM)
    double precision, allocatable :: temp(:), RBUFC(:, :), Qflc(:, :, :, :), Qfrc(:, :, :, :)

    !$acc  parallel loop collapse(4) present(Lmat,Q,Qvfi) &
    !$acc& private (Qf,Qs) async(1)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 1, N
        do ifp = 2, N
            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, sp, jfp, kfp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(ifp, sp)
            end do
            Qvfi(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) present(Lmat,Q,Qvfj) &
    !$acc& private (Qf,Qs) async(2)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 2, N
        do ifp = 1, N
            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, ifp, sp, kfp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(jfp, sp)
            end do
            Qvfj(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) present(Lmat,Q,Qvfk) &
    !$acc& private (Qf,Qs) async(3)
    do ic = 1, NCELL
        do kfp = 2, N
        do jfp = 1, N
        do ifp = 1, N
            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, ifp, jfp, sp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(kfp, sp)
            end do
            Qvfk(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(3) present(IBFINTER,IF2C,Q,Qvfi,Qvfj,Qvfk) &
    !$acc& present(Lmat,Gfp2Lfp) private(Qs,Qfl,Qfr) async(4)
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

            Qfl(1:numv) = 0.0d0

            if (faml == 1) then
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(ifpl, sp)
                end do
            else if (faml == 2) then
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(jfpl, sp)
                end do
            else
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(kfpl, sp)
                end do
            end if

            ! lets get the right solution vector at flux point
            ifpr = Gfp2Lfp(8, mfp, nfp, iface)
            jfpr = Gfp2Lfp(9, mfp, nfp, iface)
            kfpr = Gfp2Lfp(10, mfp, nfp, iface)
            ic = icright

            Qfr(1:numv) = 0.0d0

            if (famr == 1) then
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpr, kfpr, ic)
                    Qfr(1:numv) = Qfr(1:numv) + Qs(1:numv)*Lmat(ifpr, sp)
                end do
            else if (famr == 2) then
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpr, sp, kfpr, ic)
                    Qfr(1:numv) = Qfr(1:numv) + Qs(1:numv)*Lmat(jfpr, sp)
                end do
            else
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpr, jfpr, sp, ic)
                    Qfr(1:numv) = Qfr(1:numv) + Qs(1:numv)*Lmat(kfpr, sp)
                end do
            end if

            if (faml == 1) then
                Qvfi(1:numv, ifpl, jfpl, kfpl, icleft) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else if (faml == 2) then
                Qvfj(1:numv, ifpl, jfpl, kfpl, icleft) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else
                Qvfk(1:numv, ifpl, jfpl, kfpl, icleft) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            end if

            if (famr == 1) then
                Qvfi(1:numv, ifpr, jfpr, kfpr, icright) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else if (famr == 2) then
                Qvfj(1:numv, ifpr, jfpr, kfpr, icright) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else
                Qvfk(1:numv, ifpr, jfpr, kfpr, icright) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            end if

        end do  ! do loop over points on interface
        end do  ! do loop over points on interface
    end do  ! do loop over interior faces

    !$acc  parallel loop collapse(3) async(5) present(IBFINL,IF2C,Lmat,Gfp2Lfp) &
    !$acc& present(Qvfi,Qvfj,Qvfk,S1,S2,S3,Q) private(Qs,Qfl,Qfr,normf)
    DO ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            Qfl(1:numv) = 0d0
            if (faml == 1) then
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(ifpl, sp)
                end do
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(jfpl, sp)
                end do
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)
            else
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(kfpl, sp)
                end do
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)
            end if

            magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

            nx = normf(1)/magnorm
            ny = normf(2)/magnorm
            nz = normf(3)/magnorm

            Bx = Qfl(1)
            By = Qfl(2)
            Bz = Qfl(3)

            Bn = Bx*nx + By*ny + Bz*nz

            Bx = Bn*nx
            By = Bn*ny
            Bz = Bn*nz

            Qfr(1) = Qfl(1) - 2d0*Bx
            Qfr(2) = Qfl(2) - 2d0*By
            Qfr(3) = Qfl(3) - 2d0*Bz
            Qfr(4) = Qfl(4)

            if (faml == 1) then
                Qvfi(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else if (faml == 2) then
                Qvfj(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else
                Qvfk(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            end if

        end do
        end do
    END DO

    !$acc parallel loop collapse(3) async(6) present(IBFOUT,IF2C,Lmat,Gfp2Lfp) &
    !$acc& present(Qvfi,Qvfj,Qvfk,S1,S2,S3,Q) private(Qs,Qfl,Qfr,normf)
    DO ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            Qfl(1:numv) = 0d0
            if (faml == 1) then
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(ifpl, sp)
                end do
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(jfpl, sp)
                end do
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)
            else
                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(kfpl, sp)
                end do
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)
            end if

            magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

            nx = normf(1)/magnorm
            ny = normf(2)/magnorm
            nz = normf(3)/magnorm

            Bx = Qfl(1)
            By = Qfl(2)
            Bz = Qfl(3)

            Bn = Bx*nx + By*ny + Bz*nz

            Bx = Bn*nx
            By = Bn*ny
            Bz = Bn*nz

            Qfr(1) = 2d0*Bx - Qfl(1)
            Qfr(2) = 2d0*By - Qfl(2)
            Qfr(3) = 2d0*Bz - Qfl(3)
            Qfr(4) = -Qfl(4)

            if (faml == 1) then
                Qvfi(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else if (faml == 2) then
                Qvfj(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else
                Qvfk(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            end if

        end do
        end do
    END DO
    !$acc wait

    MLENGTH = N*N*(numv + 3)

    allocate (temp(MLENGTH*MAXCOMMINT), RBUFC(MLENGTH*MAXCOMMINT, NPROCCOMM))
    allocate (Qflc(numv, N, N, NPROCINT), Qfrc(numv, N, N, NPROCINT))
    !$acc enter data create(temp, RBUFC, Qflc, Qfrc)

! FIRST POST NON-BLOCKING RECEIVES
    !$acc host_data use_device(RBUFC)
    do I = 1, NPROCCOMM
        TAG = IBFPROC(COMMWITHIB(I))                     ! should be the first boundary corresponding to the respective processor
        SOURCE = COMMWITH(I)

        CALL MPI_IRECV(RBUFC(1, I), MLENGTH*NPROCINTPERPROC(SOURCE), MPI_DOUBLE_PRECISION, SOURCE, TAG, &
                       MPI_COMM_WORLD, REQHANDLE(I), IERROR)
    end do
    !$acc end host_data
! Then loop over faces and send Qfl

    do I = 1, NPROCCOMM
        !$acc  parallel loop collapse(3) present(Qflc,Q,Gfp2Lfp,Lmat,temp) &
        !$acc& private(Qs) present(IBFPROC,IF2C) &
        !$acc& present(NPROCINTPERPROC,COMMWITH,COMMWITHIB)
        do IB = 1, MAXPROCINT
            do nfp = 1, N
            do mfp = 1, N

                if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

                M = 1 + (IB - 1)*N*N*(numv + 3) + (nfp - 1)*N*(numv + 3) + (mfp - 1)*(numv + 3)

                bndOnProc = COMMWITHIB(I) - 1 + IB
                K = IBFPROC(bndOnProc)
                ic = IF2C(K, 1)

                faml = Gfp2Lfp(3, mfp, nfp, K)

                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)

                Qflc(1:numv, mfp, nfp, bndOnProc) = 0.0d0

                if (faml == 1) then
                    do sp = 1, N
                        Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                        Qflc(1:numv, mfp, nfp, bndOnProc) = &
                            Qflc(1:numv, mfp, nfp, bndOnProc) + Qs(1:numv)*Lmat(ifpl, sp)
                    end do
                else if (faml == 2) then
                    do sp = 1, N
                        Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                        Qflc(1:numv, mfp, nfp, bndOnProc) = &
                            Qflc(1:numv, mfp, nfp, bndOnProc) + Qs(1:numv)*Lmat(jfpl, sp)
                    end do
                else
                    do sp = 1, N
                        Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                        Qflc(1:numv, mfp, nfp, bndOnProc) = &
                            Qflc(1:numv, mfp, nfp, bndOnProc) + Qs(1:numv)*Lmat(kfpl, sp)
                    end do
                end if

                do ivar = 1, numv
                    temp(M + ivar - 1) = Qflc(ivar, mfp, nfp, bndOnProc)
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

! ----------------------------------------------------------
    CALL MPI_WAITALL(NPROCCOMM, REQHANDLE, ISTAT, IERROR)
! ------------------------------------------------------------

! Now receive the information and store in appropriate Qfr

    !$acc  parallel loop collapse(4) present(map1,Qfrc,RBUFC) &
    !$acc& present(NPROCINTPERPROC,COMMWITH,COMMWITHIB)
    do I = 1, NPROCCOMM
    do IB = 1, MAXPROCINT
! Loop over remote values of mfp and nfp
        do nfprm = 1, N
        do mfprm = 1, N

            if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

            M = 1 + (IB - 1)*N*N*(3 + numv) + (nfprm - 1)*N*(3 + numv) + (mfprm - 1)*(3 + numv)

            k = COMMWITHIB(I) - 1 + IB

! Local values of mfp and nfp
            mfp = map1(1, mfprm, nfprm, k)
            nfp = map1(2, mfprm, nfprm, k)
            ! Now we have all the left information
            ! Need to receive Qfr

            do ivar = 1, numv
                Qfrc(ivar, mfp, nfp, k) = RBUFC(M + ivar - 1, I)
            end do

        end do
        end do
    end do
    end do
! -----------------------------------------------------
! Now that we have Qfl and Qfr, we can call getrusanov
! -----------------------------------------------------

    !$acc  parallel loop collapse(3) present(Gfp2Lfp,IF2C,IBFPROC,Qflc,Qfrc) &
    !$acc& present(Qvfi,Qvfj,Qvfk) private(Qfl,Qfr)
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

            Qfl(1:numv) = Qflc(1:numv, mfp, nfp, IB)
            Qfr(1:numv) = Qfrc(1:numv, mfp, nfp, IB)

            if (faml == 1) then
                Qvfi(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else if (faml == 2) then
                Qvfj(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else
                Qvfk(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            end if

        end do  ! do loop over points on interface
        end do  ! do loop over points on interface
    end do  ! do loop over processor interface faces

    !$acc exit data delete(temp, RBUFC)
    !$acc exit data delete(Qflc, Qfrc)
    deallocate (temp, RBUFC)
    deallocate (Qflc, Qfrc)
    !$acc wait

    call nablaQsp

    divBloc = 0.d0
    !$acc parallel loop collapse(4) copy(divBloc) reduction(+:divBloc) present(nablaQs)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        divBloc = divBloc + (nablaQs(1, 1, is, js, ks, ic) + &
                             nablaQs(2, 2, is, js, ks, ic) + &
                             nablaQs(3, 3, is, js, ks, ic))**2
    end do
    end do
    end do
    end do

    CALL MPI_ALLREDUCE(divBloc, divBglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)

    divBout = sqrt(divBglob/(NCELLGLOB*N*N*N))

end subroutine getGlobDivB
