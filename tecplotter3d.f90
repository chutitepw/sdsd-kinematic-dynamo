!*******************************************************************************
!------------------------------------------------------------------------------
!  write this part out individually by each proc
!  Chunlei Liang  02/17/2011
!-------------------------------------------------------------------------------
SUBROUTINE tecplotter3d(Np)
    use setup3d
    IMPLICIT NONE
    INCLUDE 'mpif.h'
!
    integer, intent(in) :: Np
    integer        :: icell, ii, jj, kk, gnid, is, js, ks, i, j, nd, nd1, nd2, iedge, idir
    double precision :: xsi, eta, bet, v2, dist
    double precision :: Qs(numv), divBplot, preU(3), mag_energy, nQs(3,3)

    allocate (plotQ(9, plotnodes))
    ! u v w Bx By Bz psi B^2/2 divB

    ! allocate (plotQ(14, plotnodes))
    ! Bx By Bz psi Bxx Bxy Bxz Byx Byy Byz Bzx Bzy Bzz divB

    plotQ(:, :) = 0.d0

    do icell = 1, NCELL

        do kk = 1, Np + 1
        do jj = 1, Np + 1
        do ii = 1, Np + 1
            xsi = dble(ii - 1)/dble(Np)
            eta = dble(jj - 1)/dble(Np)
            bet = dble(kk - 1)/dble(Np)
            gnid = gnumnode(icell, kk, jj, ii)
            Qs = 0.d0
            preU = 0.d0
            divBplot = 0.d0
            mag_energy = 0.d0
            nQs = 0d0

            do ks = 1, N
            do js = 1, N
            do is = 1, N

                preU(1:3) = preU(1:3) + preUsp(1:3, is, js, ks, icell) &
                            *hval(N, is, xsi)*hval(N, js, eta)*hval(N, ks, bet)

                Qs(1:numv) = Qs(1:numv) + Q(1:numv, is, js, ks, icell) &
                             *hval(N, is, xsi)*hval(N, js, eta)*hval(N, ks, bet)

                ! nQs(1,1:3) = nQs(1,1:3) + nablaQs(1,1:3,is,js,ks,icell) &
                ! *hval(N, is, xsi)*hval(N, js, eta)*hval(N, ks, bet)

                ! nQs(2,1:3) = nQs(2,1:3) + nablaQs(2,1:3,is,js,ks,icell) &
                ! *hval(N, is, xsi)*hval(N, js, eta)*hval(N, ks, bet)

                ! nQs(3,1:3) = nQs(3,1:3) + nablaQs(3,1:3,is,js,ks,icell) &
                ! *hval(N, is, xsi)*hval(N, js, eta)*hval(N, ks, bet)

                divBplot = divBplot + (nablaQs(1, 1, is, js, ks, icell) + &
                                       nablaQs(2, 2, is, js, ks, icell) + &
                                       nablaQs(3, 3, is, js, ks, icell)) &
                           *hval(N, is, xsi)*hval(N, js, eta)*hval(N, ks, bet)

                mag_energy = mag_energy + (Q(1, is, js, ks, icell)**2 + &
                                           Q(2, is, js, ks, icell)**2 + &
                                           Q(3, is, js, ks, icell)**2)*0.5d0 &
                             *hval(N, is, xsi)*hval(N, js, eta)*hval(N, ks, bet)

            end do
            end do
            end do
            
            plotQ(1:3, gnid) = plotQ(1:3, gnid) + preU(1:3)

            plotQ(4:6, gnid) = plotQ(4:6, gnid) + Qs(1:3)

            plotQ(7, gnid) = plotQ(7, gnid) + Qs(4)

            plotQ(8, gnid) = plotQ(8, gnid) + mag_energy

            plotQ(9, gnid) = plotQ(9, gnid) + divBplot

            ! plotQ(1:4, gnid) = plotQ(1:4, gnid) + Qs(1:4)
            ! plotQ(5:7, gnid) = plotQ(5:7, gnid) + nQs(1,1:3)
            ! plotQ(8:10, gnid) = plotQ(8:10, gnid) + nQs(2,1:3)
            ! plotQ(11:13, gnid) = plotQ(11:13, gnid) + nQs(3,1:3)
            ! plotQ(14, gnid) = plotQ(14, gnid) + divBplot

        end do
        end do
        end do

    end do

    do nd = 1, plotnodes
        plotQ(1:9, nd) = plotQ(1:9, nd)/dble(gnode_factor(nd))
    end do

contains

    !***************************************
    DOUBLE PRECISION FUNCTION hval(np, i, xval)

        use setup3d
        IMPLICIT NONE

        integer, intent(in)        :: np, i
        double precision, intent(in)        :: xval
        double precision        :: hvaln, hvald
        integer        :: s

        hvaln = 1.d0
        hvald = 1.d0
        do s = 1, np
            if (s /= i) then
                hvaln = hvaln*(xval - Xs(s))
                hvald = hvald*(Xs(i) - Xs(s))
            end if
        end do

        hval = hvaln/hvald

!        write(*,*) i, xval, hval

    END FUNCTION hval

END SUBROUTINE tecplotter3d

