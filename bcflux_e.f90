! THIS IS THE SUBR TO SET THE BOUNNDARY CONDITIONS AND CAALCULATE FLUXES AT BOUNDARY FACES

SUBROUTINE BCflux
    use setup3d
    IMPLICIT NONE
    INCLUDE 'mpif.h'
    integer :: faml, mfp, kfpl
    integer :: nfp, ifpl, jfpl, ic, iface, sp, ifn, sign_l, sign_r
    double precision, dimension(numv) :: Qs, Qfl, Qfr, Fnl, Fnr, eigv
    double precision :: normf(3), VN, magnorm
    double precision :: Bx, By, Bz, Bn, preUl(3), preUr(3), nx, ny, nz

    !$acc routine (getrusanovflux) seq
    !$acc routine (getflux_exact_bot) seq
    !$acc routine (getflux_exact_top) seq

    sign_r = 1

    ! ********************************************************
    ! Wall Faces, now INLET BC with constat Temp flux
    ! ********************************************************

    !$acc  parallel loop collapse(3) async(1) present(IBFINL,IF2C,Lmat,Gfp2Lfp,F1,G2,H3) &
    !$acc& present(Qvfi,Qvfj,Qvfk,S1,S2,S3,Q) &
    !$acc& private(Qs,Qfl,Qfr,Fnl,normf,preUl,preUr) &
    !$acc& private(faml,ifpl,jfpl,kfpl,sign_l,magnorm)
    DO ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            sign_l = 1
            Qfl(1:numv) = 0d0
            if (faml == 1) then

                preUl(:) = preUifp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(ifpl, sp)
                end do
                if (ifpl == 1) sign_l = -1
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then

                preUl(:) = preUjfp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(jfpl, sp)
                end do
                if (jfpl == 1) sign_l = -1
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)
            else

                preUl(:) = preUkfp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(kfpl, sp)
                end do
                if (kfpl == 1) sign_l = -1
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)
            end if

            preUr(:) = preUl(:)

            magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

            nx = normf(1)*sign_l/magnorm
            ny = normf(2)*sign_l/magnorm
            nz = normf(3)*sign_l/magnorm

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

            call getrusanovflux(preUl,preUr,Qfl,Qfr,Fnl,Fnr,normf,sign_l,sign_r,eigv)

            if (faml == 1) then
                F1(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else if (faml == 2) then
                G2(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else
                H3(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            end if
        end do
        end do

    END DO  !

    ! ********************************************************
    ! Wall Faces, now outlET BC with constat entropy flux
    ! ********************************************************

    !$acc parallel loop collapse(3) async(2) present(IBFOUT,IF2C,Lmat,Gfp2Lfp,F1,G2,H3) &
    !$acc& present(Qvfi,Qvfj,Qvfk,S1,S2,S3,Q) &
    !$acc& private(Qs,Qfl,Qfr,Fnl,normf,preUl,preUr) &
    !$acc& private(faml,ifpl,jfpl,kfpl,sign_l,magnorm)
    DO ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            sign_l = 1
            Qfl(1:numv) = 0d0
            if (faml == 1) then

                preUl(:) = preUifp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(ifpl, sp)
                end do
                if (ifpl == 1) sign_l = -1
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then

                preUl(:) = preUjfp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(jfpl, sp)
                end do
                if (jfpl == 1) sign_l = -1
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)
            else

                preUl(:) = preUkfp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(kfpl, sp)
                end do
                if (kfpl == 1) sign_l = -1
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)
            end if

            preUr(:) = preUl(:)

            magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

            nx = normf(1)*sign_l/magnorm
            ny = normf(2)*sign_l/magnorm
            nz = normf(3)*sign_l/magnorm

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

            call getrusanovflux(preUl,preUr,Qfl,Qfr,Fnl,Fnr,normf,sign_l,sign_r,eigv)

            if (faml == 1) then
                F1(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else if (faml == 2) then
                G2(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else
                H3(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            end if
        end do
        end do

    END DO

    !$acc wait

END SUBROUTINE BCflux

