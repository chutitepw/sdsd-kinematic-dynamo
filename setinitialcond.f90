SUBROUTINE SETINITIALCOND

    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    integer :: ic, is, js, ks, istart, k
    double precision :: radcomp, dist, distm, distp, Ttemp, rhotemp
    double precision :: Bx, By, Bz, B0_tor,B0_pol, Bd, Btor_p, Bpol_r, Bpol_t
    double precision :: A_p, dAdr, dAdt
    double precision :: Rtacbot, Rtactop, Delta, x, y, z, r, theta, phi

    if (rank .eq. 0) print *, 'start setting initial conditions ...'
    !write(*,*) "enter setinitialcond, ",rank

    istart = 0

    ! the Rtacbot and Rtactop and Delta here give a good graph between 0.69 and 0.75 for B0
    Rtacbot = ROUTLET*0.7d0
    Rtactop = ROUTLET*0.74d0
    Delta = ROUTLET*0.004d0

!    Rtacbot = ROUTLET*0.66d0
!    Rtactop = ROUTLET*0.77d0
!    Delta = ROUTLET*0.018d0

    ! B0 = 250d0
    B0_tor = initmag_tor
    B0_pol = initmag_pol
    Bd = -0.008d0*B0_tor

    Btor_p = 0d0; Bpol_r = 0d0; Bpol_t = 0d0

    !$acc  parallel loop collapse(4) present(XXsolu,Q) async(9)
    DO ic = 1, NCELL
        DO ks = 1, N
        DO js = 1, N
        DO is = 1, N

            x = XXsolu(1, is, js, ks, ic)
            y = XXsolu(2, is, js, ks, ic)
            z = XXsolu(3, is, js, ks, ic)

            ! calculate radius
            r = sqrt(x**2 + y**2 + z**2)

            ! calculate theta
            theta = acos(z/r)

            ! calculate phi
            phi = sign(1d0, y)*acos(x/sqrt(x**2 + y**2))

            Btor_p = B0_tor/2d0*(cos(theta)/abs(cos(theta)))*(erf((r - Rtacbot)/Delta) - erf((r - Rtactop)/Delta))
            Bpol_r = B0_pol*((ROUTLET/r)**3)*(2*cos(theta))
            Bpol_t = B0_pol*((ROUTLET/r)**3)*(sin(theta))

            
            ! A_p     = Bd*sin(theta)/(r)**3 * ((r-0.7d0*ROUTLET)/(0.3d0*ROUTLET))
            ! dAdr    = Bd*sin(theta)/(r)**4 * ((3d0*0.7d0*ROUTLET - 2d0*r)/(0.3d0*ROUTLET))
            ! dAdt    = Bd*cos(theta)/(r)**3 * ((r-0.7d0*ROUTLET)/(0.3d0*ROUTLET))
            ! if (r .gt. 0.7d0*ROUTLET) then
            !     Bpol_r  = (A_p*cos(theta) + dAdt*sin(theta))/(r*sin(theta))
            !     Bpol_t  = -(A_p + r*dAdr)
            ! else
            !     Bpol_r = 0d0
            !     Bpol_t = 0d0
            ! end if

            ! A_p     = Bd*sin(theta)/(r/ROUTLET)**3 * ((r-0.7d0*ROUTLET)/(0.3d0*ROUTLET))
            ! dAdr    = Bd*sin(theta)/(r/ROUTLET)**4 * ((3d0*0.7d0*ROUTLET - 2d0*r)/(0.3d0*ROUTLET))
            ! dAdt    = Bd*cos(theta)/(r/ROUTLET)**3 * ((r-0.7d0*ROUTLET)/(0.3d0*ROUTLET))
            ! if (r .gt. 0.7d0*ROUTLET) then
            !     Bpol_r  = (A_p*cos(theta) + dAdt*sin(theta))/(r/ROUTLET*sin(theta))
            !     Bpol_t  = -(A_p + r/ROUTLET*dAdr)
            ! else
            !     Bpol_r = 0d0
            !     Bpol_t = 0d0
            ! end if

            A_p    = sin(theta)/(r/ROUTLET)**3 * ((r/ROUTLET-0.7d0)/(0.3d0))
            dAdr   = sin(theta)/(r/ROUTLET)**4 * ((3d0*0.7d0 - 2d0*r/ROUTLET)/(0.3d0))
            dAdt   = cos(theta)/(r/ROUTLET)**3 * ((r/ROUTLET-0.7d0)/(0.3d0))
            
            Bpol_r = Bpol_r + Bd*(A_p*cos(theta) + dAdt*sin(theta))/(r/ROUTLET*sin(theta))
            Bpol_t = Bpol_t - Bd*(A_p + r/ROUTLET*dAdr)

            Bx = sin(theta)*cos(phi)*Bpol_r + cos(theta)*cos(phi)*Bpol_t - sin(phi)*Btor_p
            By = sin(theta)*sin(phi)*Bpol_r + cos(theta)*sin(phi)*Bpol_t + cos(phi)*Btor_p
            Bz = cos(theta)*Bpol_r - sin(theta)*Bpol_t

            Q(1, is, js, ks, ic) = Bx
            Q(2, is, js, ks, ic) = By
            Q(3, is, js, ks, ic) = Bz

            Q(4, is, js, ks, ic) = 0.d0

        END DO
        END DO
        END DO
    END DO

    !write(*,*) "exit setinitialcond, ",rank
    if (rank .eq. 0) print *, 'completed setting initial conditions ...'

    iter = 0
    ctime = epsilon(ctime)

END SUBROUTINE SETINITIALCOND

