subroutine compute_Gauss_integral_coefficient
    use setup3d, only: G_omega, G_psi, rank, N
    IMPLICIT NONE
    include 'mpif.h'

    integer :: I, int_num

    int_num = ceiling(N/2d0)

    allocate (G_omega(int_num))
    allocate (G_psi(int_num))

    if (int_num .eq. 1) then
        G_omega(1) = 2.0d0

        G_psi(1) = 0.0d0
    else if (int_num .eq. 2) then
        G_omega(1) = 1.0d0
        G_omega(2) = 1.0d0

        G_psi(1) = -sqrt(1.0d0/3.0d0)
        G_psi(2) = sqrt(1.0d0/3.0d0)
    else if (int_num .eq. 3) then
        G_omega(1) = 5.0d0/9.0d0
        G_omega(2) = 8.0d0/9.0d0
        G_omega(3) = 5.0d0/9.0d0

        G_psi(1) = -sqrt(3.0d0/5.0d0)
        G_psi(2) = 0.0d0
        G_psi(3) = sqrt(3.0d0/5.0d0)
    else if (int_num .eq. 4) then
        G_omega(1) = (18.0d0 - sqrt(30.0d0))/36.0d0
        G_omega(2) = (18.0d0 + sqrt(30.0d0))/36.0d0
        G_omega(3) = (18.0d0 + sqrt(30.0d0))/36.0d0
        G_omega(4) = (18.0d0 - sqrt(30.0d0))/36.0d0

        G_psi(1) = -sqrt(3.0d0/7.0d0 + 2.0d0/7.0d0*sqrt(6.0d0/5.0d0))
        G_psi(2) = -sqrt(3.0d0/7.0d0 - 2.0d0/7.0d0*sqrt(6.0d0/5.0d0))
        G_psi(3) = sqrt(3.0d0/7.0d0 - 2.0d0/7.0d0*sqrt(6.0d0/5.0d0))
        G_psi(4) = sqrt(3.0d0/7.0d0 + 2.0d0/7.0d0*sqrt(6.0d0/5.0d0))
    else if (int_num .eq. 5) then
        G_omega(1) = (322.0d0 - 13.0d0*sqrt(70.0d0))/900.0d0
        G_omega(2) = (322.0d0 + 13.0d0*sqrt(70.0d0))/900.0d0
        G_omega(3) = 128.0d0/225.0d0
        G_omega(4) = (322.0d0 + 13.0d0*sqrt(70.0d0))/900.0d0
        G_omega(5) = (322.0d0 - 13.0d0*sqrt(70.0d0))/900.0d0

        G_psi(1) = -1.0d0/3.0d0*sqrt(5.0d0 + 2.0d0*sqrt(10.0d0/7.0d0))
        G_psi(2) = -1.0d0/3.0d0*sqrt(5.0d0 - 2.0d0*sqrt(10.0d0/7.0d0))
        G_psi(3) = 0.0d0
        G_psi(4) = 1.0d0/3.0d0*sqrt(5.0d0 - 2.0d0*sqrt(10.0d0/7.0d0))
        G_psi(5) = 1.0d0/3.0d0*sqrt(5.0d0 + 2.0d0*sqrt(10.0d0/7.0d0))
    else if (int_num .eq. 6) then
        G_omega(1) = 0.1713244923791704d0
        G_omega(2) = 0.3607615730481386d0
        G_omega(3) = 0.4679139345726910d0
        G_omega(4) = 0.4679139345726910d0
        G_omega(5) = 0.3607615730481386d0
        G_omega(6) = 0.1713244923791704d0

        G_psi(1) = -0.9324695142031521d0
        G_psi(2) = -0.6612093864662645d0
        G_psi(3) = -0.2386191860831969d0
        G_psi(4) = 0.2386191860831969d0
        G_psi(5) = 0.6612093864662645d0
        G_psi(6) = 0.9324695142031521d0
    else if (int_num .eq. 7) then
        G_omega(1) = 0.1294849661688697d0
        G_omega(2) = 0.2797053914892766d0
        G_omega(3) = 0.3818300505051189d0
        G_omega(4) = 0.4179591836734694d0
        G_omega(5) = 0.3818300505051189d0
        G_omega(6) = 0.2797053914892766d0
        G_omega(7) = 0.1294849661688697d0

        G_psi(1) = -0.9491079123427585d0
        G_psi(2) = -0.7415311855993945d0
        G_psi(3) = -0.4058451513773972d0
        G_psi(4) = 0.d0
        G_psi(5) = 0.4058451513773972d0
        G_psi(6) = 0.7415311855993945d0
        G_psi(7) = 0.9491079123427585d0
    else if (int_num .eq. 8) then
        G_omega(1) = 0.1012285362903763d0
        G_omega(2) = 0.2223810344533745d0
        G_omega(3) = 0.3137066458778873d0
        G_omega(4) = 0.3626837833783620d0
        G_omega(5) = 0.3626837833783620d0
        G_omega(6) = 0.3137066458778873d0
        G_omega(7) = 0.2223810344533745d0
        G_omega(8) = 0.1012285362903763d0

        G_psi(1) = -0.9602898564975363d0
        G_psi(2) = -0.7966664774136267d0
        G_psi(3) = -0.5255324099163290d0
        G_psi(4) = -0.1834346424956498d0
        G_psi(5) = 0.1834346424956498d0
        G_psi(6) = 0.5255324099163290d0
        G_psi(7) = 0.7966664774136267d0
        G_psi(8) = 0.9602898564975363d0
    else if (int_num .eq. 9) then
        G_omega(1) = 0.0812743883615744d0
        G_omega(2) = 0.1806481606948574d0
        G_omega(3) = 0.2606106964029354d0
        G_omega(4) = 0.3123470770400029d0
        G_omega(5) = 0.3302393550012598d0
        G_omega(6) = 0.3123470770400029d0
        G_omega(7) = 0.2606106964029354d0
        G_omega(8) = 0.1806481606948574d0
        G_omega(9) = 0.0812743883615744d0

        G_psi(1) = -0.9681602395076261d0
        G_psi(2) = -0.8360311073266358d0
        G_psi(3) = -0.6133714327005904d0
        G_psi(4) = -0.3242534234038089d0
        G_psi(5) = 0.d0
        G_psi(6) = 0.3242534234038089d0
        G_psi(7) = 0.6133714327005904d0
        G_psi(8) = 0.8360311073266358d0
        G_psi(9) = 0.9681602395076261d0
    else if (int_num .eq. 10) then
        G_omega(1) = 0.0666713443086881d0
        G_omega(2) = 0.1494513491505806d0
        G_omega(3) = 0.2190863625159820d0
        G_omega(4) = 0.2692667193099963d0
        G_omega(5) = 0.2955242247147529d0
        G_omega(6) = 0.2955242247147529d0
        G_omega(7) = 0.2692667193099963d0
        G_omega(8) = 0.2190863625159820d0
        G_omega(9) = 0.1494513491505806d0
        G_omega(10) = 0.0666713443086881d0

        G_psi(1) = -0.9739065285171717d0
        G_psi(2) = -0.8650633666889845d0
        G_psi(3) = -0.6794095682990244d0
        G_psi(4) = -0.4333953941292472d0
        G_psi(5) = -0.1488743389816312d0
        G_psi(6) = 0.1488743389816312d0
        G_psi(7) = 0.4333953941292472d0
        G_psi(8) = 0.6794095682990244d0
        G_psi(9) = 0.8650633666889845d0
        G_psi(10) = 0.9739065285171717d0
    else
        if (rank .eq. 0) print *, 'Maximum order of Gauss integration is 10 !!!'
        stop
    end if

    do I = 1, int_num
        G_psi(I) = (G_psi(I) + 1.d0)/2.d0
        G_omega(I) = G_omega(I)/2.d0
    end do

    !$acc enter data copyin(G_omega,G_psi)

end subroutine compute_Gauss_integral_coefficient

SUBROUTINE calcjacob_gauss_integral
    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    integer :: ic, k, is, js, ks, int_num
    double precision :: xi, eta, beta, xxs(3, 8), coor_der(3, 3), xx(3)
    double precision :: xxi, yxi, zxi, xeta, yeta, zeta, xbeta, ybeta, zbeta
    
    !$acc routine (Deri_transfinite) seq
    !$acc routine (Coor_transfinite) seq

    int_num = ceiling(N/2d0)

    allocate (JacGa(int_num, int_num, int_num, NCELL))
    allocate (rhoGa(int_num, int_num, int_num, NCELL))
    !$acc enter data create(JacGa, rhoGa)

    !$acc  parallel loop collapse(4) private(xxs) present(XV,YV,ZV,IVCELL,JacGa,rhoGa,G_psi) &
    !$acc& private(coor_der,xx)
    DO ic = 1, NCELL
        DO ks = 1, int_num
        DO js = 1, int_num
        DO is = 1, int_num

            xxs(1, :) = XV(IVCELL(ic, :))
            xxs(2, :) = YV(IVCELL(ic, :))
            xxs(3, :) = ZV(IVCELL(ic, :))
            
            xi = G_psi(is)
            eta = G_psi(js)
            beta = G_psi(ks)

            CALL Deri_transfinite(xxs, xi, eta, beta, coor_der)
            call Coor_transfinite(xxs, xi, eta, beta, xx)

            rhoGa(is, js, ks, ic) = 1d0*(ROUTLET/sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2) - 0.95d0)**1.5d0

            xxi = coor_der(1, 1)
            yxi = coor_der(2, 1)
            zxi = coor_der(3, 1)

            xeta = coor_der(1, 2)
            yeta = coor_der(2, 2)
            zeta = coor_der(3, 2)

            xbeta = coor_der(1, 3)
            ybeta = coor_der(2, 3)
            zbeta = coor_der(3, 3)

            JacGa(is, js, ks, ic) = xxi*yeta*zbeta + xeta*ybeta*zxi + xbeta*yxi*zeta &
                                    - xxi*ybeta*zeta - xeta*yxi*zbeta - xbeta*yeta*zxi

        END DO
        END DO
        END DO
    END DO

END SUBROUTINE calcjacob_gauss_integral

SUBROUTINE calcjacob_gauss_integral_surface
    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    integer :: ifn, k, nfp, mfp, int_num, iface, ic, faml
    double precision :: xi, eta, beta, xxs(3, 8), coor_der(3, 3), xx(3)
    double precision :: xxi, yxi, zxi, xeta, yeta, zeta, xbeta, ybeta, zbeta
    
    !$acc routine (Deri_transfinite) seq
    !$acc routine (Coor_transfinite) seq

    int_num = ceiling(N/2d0)

    allocate (JacGas(int_num, int_num, NOUTLET))
    allocate (coorGas(3, int_num, int_num, NOUTLET))
    !$acc enter data create(JacGas,coorGas)

    !$acc  parallel loop collapse(3) private(xxs) present(XV,YV,ZV,IVCELL,JacGas,coorGas,G_psi) &
    !$acc& private(coor_der,xx)
    DO ifn = 1, NOUTLET
        DO nfp = 1, int_num
        DO mfp = 1, int_num

            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            xxs(1, :) = XV(IVCELL(ic, :))
            xxs(2, :) = YV(IVCELL(ic, :))
            xxs(3, :) = ZV(IVCELL(ic, :))
            
            if (faml .eq. 1) then
                xi = Xf(Gfp2Lfp(5, mfp, nfp, iface))
                eta = G_psi(mfp)
                beta = G_psi(nfp)
            else if (faml .eq. 2) then
                xi = G_psi(mfp)
                eta = Xf(Gfp2Lfp(6, mfp, nfp, iface))
                beta = G_psi(nfp)
            else if (faml .eq. 3) then
                xi = G_psi(mfp)
                eta = G_psi(nfp)
                beta = Xf(Gfp2Lfp(7, mfp, nfp, iface))
            end if

            CALL Deri_transfinite(xxs, xi, eta, beta, coor_der)
            CALL Coor_transfinite(xxs, xi, eta, beta, xx)
            
            coorGas(1:3, mfp, nfp, ifn) = xx(1:3)

            xxi = coor_der(1, 1)
            yxi = coor_der(2, 1)
            zxi = coor_der(3, 1)

            xeta = coor_der(1, 2)
            yeta = coor_der(2, 2)
            zeta = coor_der(3, 2)

            xbeta = coor_der(1, 3)
            ybeta = coor_der(2, 3)
            zbeta = coor_der(3, 3)

            JacGas(mfp, nfp, ifn) = xxi*yeta*zbeta + xeta*ybeta*zxi + xbeta*yxi*zeta &
                                     - xxi*ybeta*zeta - xeta*yxi*zbeta - xbeta*yeta*zxi

        END DO
        END DO
    END DO

END SUBROUTINE calcjacob_gauss_integral_surface

SUBROUTINE compute_global_integrals
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: ig, jg, kg, is, js, ks, ic, int_num
    double precision :: xsi, eta, bet, Qs(numv), Ugp(3), hhval, volume
    double precision :: kE, kE_g, magE, magE_g, totE, v2, rho, rad

    !$acc routine(hhval) seq

    int_num = ceiling(N/2d0)

    kE = 0.d0
    magE = 0d0
    !$acc  parallel loop collapse(4) gang vector reduction(+:kE) reduction(+:magE) &
    !$acc& private(Qs,Ugp) present(G_psi,G_omega,Q,JacGa,rhoGa) copy(kE,magE)
    do ic = 1, NCELL
        do kg = 1, int_num
        do jg = 1, int_num
        do ig = 1, int_num

            Ugp = 0d0
            Qs = 0.d0
            xsi = G_psi(ig)
            eta = G_psi(jg)
            bet = G_psi(kg)
            do ks = 1, N
            do js = 1, N
            do is = 1, N
                Ugp(1:3) = Ugp(1:3) + preUsp(1:3, is, js, ks, ic) &
                           *hhval(is, xsi)*hhval(js, eta)*hhval(ks, bet)
                Qs(1:numv) = Qs(1:numv) + Q(1:numv, is, js, ks, ic) &
                             *hhval(is, xsi)*hhval(js, eta)*hhval(ks, bet)
            end do
            end do
            end do
            
            v2 = Ugp(1)**2 + Ugp(2)**2 + Ugp(3)**2
            kE = kE + 0.5d0*rhoGa(ig,jg,kg,ic)*v2* &
                 G_omega(ig)*G_omega(jg)*G_omega(kg)*JacGa(ig, jg, kg, ic)

            magE = magE + 0.5d0*(Qs(1)**2 + Qs(2)**2 + Qs(3)**2)* &
                   G_omega(ig)*G_omega(jg)*G_omega(kg)*JacGa(ig, jg, kg, ic)

        end do
        end do
        end do
    end do

    CALL MPI_ALLREDUCE(kE, kE_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    CALL MPI_ALLREDUCE(magE, magE_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)

    volume = 4.d0/3d0*pi*(Routlet**3.d0 - Rinlet**3.d0)

    kE_g = kE_g/volume
    magE_g = magE_g/volume
    totE = kE_g + magE_g

    if (rank .eq. 0) then
        open (20, file='energy.out', position='append')
        write (20, '(I12, 4(4X, E22.16))') iter, currentDay, totE, kE_g, magE_g
        close (20)
    end if

END SUBROUTINE compute_global_integrals

SUBROUTINE compute_surface_integrals
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: nfp, mfp, is, js, ks, ic, int_num, ifn, iface, faml
    double precision :: xsi, eta, bet, Qs(numv), xxgp(3), hhval
    double precision :: Br, Br_g

    !$acc routine(hhval) seq

    int_num = ceiling(N/2d0)

    Br = 0d0
    !$acc  parallel loop collapse(3) gang vector reduction(+:Br) &
    !$acc& private(Qs) present(G_psi,G_omega,Q,JacGas,coorGas) copy(Br)
    do ifn = 1, NOUTLET
        do nfp = 1, int_num
        do mfp = 1, int_num

            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            Qs = 0.d0
            if (faml .eq. 1) then
                xsi = Xf(Gfp2Lfp(5, mfp, nfp, iface))
                eta = G_psi(mfp)
                bet = G_psi(nfp)
            else if (faml .eq. 2) then
                xsi = G_psi(mfp)
                eta = Xf(Gfp2Lfp(6, mfp, nfp, iface))
                bet = G_psi(nfp)
            else if (faml .eq. 3) then
                xsi = G_psi(mfp)
                eta = G_psi(nfp)
                bet = Xf(Gfp2Lfp(7, mfp, nfp, iface))
            end if
            do ks = 1, N
            do js = 1, N
            do is = 1, N
                Qs(1:numv) = Qs(1:numv) + Q(1:numv, is, js, ks, ic) &
                             *hhval(is, xsi)*hhval(js, eta)*hhval(ks, bet)
            end do
            end do
            end do
            xxgp(1:3) = coorGas(1:3, mfp, nfp, ifn)

            Br = Br + abs(Qs(1)*xxgp(1) + Qs(2)*xxgp(2) + Qs(3)*xxgp(3)) &
                 /sqrt(xxgp(1)**2 + xxgp(2)**2 + xxgp(3)**2) &
                 *G_omega(mfp)*G_omega(nfp)*JacGas(mfp,nfp,ifn)

        end do
        end do
    end do

    CALL MPI_ALLREDUCE(Br, Br_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)

    if (rank .eq. 0) then
        open (20, file='unsignedSurfFlux.out', position='append')
        write (20, *) iter, currentDay, Br_g
        close (20)
    end if

END SUBROUTINE compute_surface_integrals

FUNCTION hhval(i, xval)
    use setup3d, only: n, Xs
    IMPLICIT NONE

    !$acc routine seq
    INTEGER, INTENT(IN) :: i
    INTEGER :: np
    double precision, intent(in) :: xval
    double precision :: hhval, hvaln, hvald
    integer :: s

    hvaln = 1.0d0
    hvald = 1.0d0
    np = n
    do s = 1, np
        if (s /= i) then
            hvaln = hvaln*(xval - Xs(s))
            hvald = hvald*(Xs(i) - Xs(s))
        end if
    end do

    hhval = hvaln/hvald

END FUNCTION hhval
