SUBROUTINE BCvisflux

    use setup3d
    IMPLICIT NONE
    INCLUDE 'mpif.h'

    integer :: faml
    integer :: nfp, ifpl, jfpl, sp, ifn, kfpl, mfp, ic, iface
    double precision, dimension(numv) :: Qfl, Qfr, Qfl2, Qfr2, Qfl3, Qfr3

    !$acc  parallel loop collapse(3) private(Qfl, Qfr, Qfl2, Qfr2, Qfl3, Qfr3) async(1) &
    !$acc& present(IBFINL,IF2C,Gfp2Lfp,nablaQvfi,nablaQvfj,nablaQvfk,nablaQs,Lmat) &
    !$acc& private(faml,ifpl,jfpl,kfpl)
    DO ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            Qfl(1:numv) = 0.d0
            Qfl2(1:numv) = 0.d0
            Qfl3(1:numv) = 0.d0

            if (faml == 1) then
                do sp = 1, N
                    Qfl(1:numv) = Qfl(1:numv) + nablaQs(1:numv, 1, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                    Qfl2(1:numv) = Qfl2(1:numv) + nablaQs(1:numv, 2, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                    Qfl3(1:numv) = Qfl3(1:numv) + nablaQs(1:numv, 3, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                end do

            else if (faml == 2) then
                do sp = 1, N
                    Qfl(1:numv) = Qfl(1:numv) + nablaQs(1:numv, 1, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                    Qfl2(1:numv) = Qfl2(1:numv) + nablaQs(1:numv, 2, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                    Qfl3(1:numv) = Qfl3(1:numv) + nablaQs(1:numv, 3, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                end do

            else if (faml == 3) then
                do sp = 1, N
                    Qfl(1:numv) = Qfl(1:numv) + nablaQs(1:numv, 1, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)
                    Qfl2(1:numv) = Qfl2(1:numv) + nablaQs(1:numv, 2, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)
                    Qfl3(1:numv) = Qfl3(1:numv) + nablaQs(1:numv, 3, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)

                end do
            end if !faml loop

            Qfr(1:numv) = Qfl(1:numv)
            Qfr2(1:numv) = Qfl2(1:numv)
            Qfr3(1:numv) = Qfl3(1:numv)

            if (faml == 1) then
                nablaQvfi(1:numv, 1, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfi(1:numv, 2, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfi(1:numv, 3, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)
            else if (faml == 2) then
                nablaQvfj(1:numv, 1, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfj(1:numv, 2, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfj(1:numv, 3, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)
            else
                nablaQvfk(1:numv, 1, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfk(1:numv, 2, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfk(1:numv, 3, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)
            end if
        end do
        end do

    END DO

    !$acc parallel loop collapse(3) private(Qfl, Qfr, Qfl2, Qfr2, Qfl3, Qfr3) async(2) &
    !$acc& present(IBFOUT,IF2C,Gfp2Lfp,nablaQvfi,nablaQvfj,nablaQvfk,nablaQs,Lmat) &
    !$acc& private(faml,ifpl,jfpl,kfpl)
    DO ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            Qfl(1:numv) = 0.d0
            Qfl2(1:numv) = 0.d0
            Qfl3(1:numv) = 0.d0

            if (faml == 1) then
                do sp = 1, N
                    Qfl(1:numv) = Qfl(1:numv) + nablaQs(1:numv, 1, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                    Qfl2(1:numv) = Qfl2(1:numv) + nablaQs(1:numv, 2, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                    Qfl3(1:numv) = Qfl3(1:numv) + nablaQs(1:numv, 3, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                end do

            else if (faml == 2) then
                do sp = 1, N
                    Qfl(1:numv) = Qfl(1:numv) + nablaQs(1:numv, 1, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                    Qfl2(1:numv) = Qfl2(1:numv) + nablaQs(1:numv, 2, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                    Qfl3(1:numv) = Qfl3(1:numv) + nablaQs(1:numv, 3, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                end do

            else if (faml == 3) then
                do sp = 1, N
                    Qfl(1:numv) = Qfl(1:numv) + nablaQs(1:numv, 1, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)
                    Qfl2(1:numv) = Qfl2(1:numv) + nablaQs(1:numv, 2, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)
                    Qfl3(1:numv) = Qfl3(1:numv) + nablaQs(1:numv, 3, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)

                end do
            end if !faml loop
!
            Qfr(1:numv) = Qfl(1:numv)
            Qfr2(1:numv) = Qfl2(1:numv)
            Qfr3(1:numv) = Qfl3(1:numv)

            if (faml == 1) then
                nablaQvfi(1:numv, 1, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfi(1:numv, 2, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfi(1:numv, 3, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)
            else if (faml == 2) then
                nablaQvfj(1:numv, 1, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfj(1:numv, 2, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfj(1:numv, 3, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)
            else
                nablaQvfk(1:numv, 1, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfk(1:numv, 2, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfk(1:numv, 3, ifpl, jfpl, kfpl, ic) = 0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)
            end if
        end do
        end do

    END DO

    !$acc wait
    
end SUBROUTINE BCvisflux

