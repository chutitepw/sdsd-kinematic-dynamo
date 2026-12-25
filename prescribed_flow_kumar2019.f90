subroutine background_flow_kumar2019(xx, vxx, eta)

    use setup3d ! use project setup file
    IMPLICIT none

    !$acc routine seq

    double precision, intent(in) :: xx(3)
    double precision, intent(out) :: vxx(3), eta ! [cm/s, cm/s, cm/s], [cm^2s^-1]

    ! *** coordinate transformation parameters ***
    double precision :: RTP(3)  ! spherical coordinates

    ! *** other paramters ***
    ! integer :: i ! indexer for loops

    ! *** general parameters ***
    double precision :: cylrad, rho, R_S
    double precision :: vRTP(3) ! [cm/s, cm/s, cm/s]
    ! *** differential rotation parameters ***
    double precision :: omega_c, rc, c2, d1, omega, u1

    ! *** meridional velocity parameters ***
    double precision :: m, p, xi_b, xi, u0
    double precision :: l1, l2
    ! *** magnetic diffusivity parameters ***
    double precision :: eta0, etac, etas
    double precision :: r5, r6, d6, d7

    ! *** convert xx to RTP ***
    ! calculate radius
    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)

    ! calculate theta
    RTP(2) = acos(xx(3)/RTP(1))

    ! calculate phi
    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

    R_S = ROUTLET

    ! *** differential rotation parameters ***
    omega_c = 0.92d0
    c2 = 0.2d0
    rc = 0.7d0*R_S
    d1 = 0.15*R_S
    u0 = 12.5d0*100d0
    u1 = 2000d0*100d0
    ! *** Vr and Vt parameters ***
    xi_b = 0.54d0
    m = 0.5d0
    p = 0.25d0
    l1 = (2d0*m + 1d0)*(m + p)*(xi_b**(-m))/((m + 1d0)*p)
    l2 = (2d0*m + p + 1d0)*(m)*(xi_b**(-(m + p)))/((m + 1d0)*p)
    xi = R_S/RTP(1) - 1d0
    if (xi .le. 0.0d0) then
        xi = 0.0d0
    end if
    ! *** magnetic diffusivity parameters ***
    eta0 = 4.0d8
    etas = 1.0d12
    etac = 7.0d10
    ! r5 = 0.71d0 *R_S
    if (flatteneta .eq. 1) then
        r5 = 0d0
    else
        r5 = 0.71d0*R_S
    end if
    r6 = 0.95d0*R_S
    d6 = 0.03d0*R_S
    d7 = 0.025d0*R_S
    ! *** calculate prescribed flow ***
    ! * calculate differential rotation *
    omega = 0.5d0*(1d0 + erf((RTP(1) - rc)/d1))*(1d0 - omega_c - c2*cos(RTP(2))**2d0)! + omega_c
    ! * calculate Vr *
    vRTP(1) = 2d0*u0*((R_S/RTP(1))**2d0)*((-1d0)/(m + 1d0) + (l1*xi**m)/(2d0*m + 1d0) - (l2*xi**(m + p))/ &
                                      (2d0*m + p + 1d0))*xi*(2d0*(cos(RTP(2)))**2 - (sin(RTP(2)))**2)
    ! * calculate Vt *
    vRTP(2) = 2d0*u0*((R_S/RTP(1))**3d0)*(-1d0 + l1*(xi**m) - l2*(xi**(m + p)))*sin(RTP(2))*cos(RTP(2))
    ! * calculate Vp *
    vRTP(3) = u1*RTP(1)*omega*sin(RTP(2))/R_S
    ! * calculate magnetic diffusivity *
    eta = eta0 + (etac - eta0)*(1d0 + erf((RTP(1) - r5)/d6)) + (etas - etac - eta0)*(1d0 + erf((RTP(1) - r6)/d7))

    if (eta .lt. 0d0) then
        print *, "eta: ", eta
        print *, "RTP(1): ", RTP(1)
        stop
    end if

    ! ** convert spherical velocity to cartesian velocity (for plotting) **
    vxx(1) = vRTP(1)*sin(RTP(2))*cos(RTP(3)) + vRTP(2)*cos(RTP(2))*cos(RTP(3)) - vRTP(3)*sin(RTP(3))
    vxx(2) = vRTP(1)*sin(RTP(2))*sin(RTP(3)) + vRTP(2)*cos(RTP(2))*sin(RTP(3)) + vRTP(3)*cos(RTP(3))
    vxx(3) = vRTP(1)*cos(RTP(2)) - vRTP(2)*sin(RTP(2))

    ! vxx(:) = vrtp(:)

    ! to convert cartesian to spherical velocity
    ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
    ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
    ! vRTP(3) = vxx(2)*cos(RTP(3)) - vxx(1)*sin(RTP(3))
end subroutine background_flow_kumar2019

!     ! *** Bouyancy Velocity Parameters ***
! double precision :: sigma_theta, sigma_phi,phibar,thetabar !theta=[-35,35], phi = [0,360] randomly selected points
! double precision :: Vb0, BphiL, BphiH
! double precision :: Vr_temp
! ! *** Coriolis Force ***
! double precision :: Vtt, Vpt, Vtt0, Vpt0
! double precision :: delta, zeta, delta0
! double precision :: Vt_temp, Vp_temp
! double precision :: rbar, r0bar

!     ! *** Bouyancy Velocity Parameters ***
! Vb0 = 94.5d2
! sigma_phi = 5.0d0*pi/180d0!in rad
! sigma_theta = 5.0d0*pi/180d0 !in rad

! phibar = 180d0*pi/180d0 !TEMPORARY TEST LOCATION,KUMAR USES RANDOMLY GENERATED
! thetabar = 20d0*pi/180d0 !TEMPORARY TEST LOCATION,KUMAR USES RANDOMLY GENERATED

!     ! *** Coriolis Parameters ***
! delta0 = 5d0*pi*0.7d0*R_S/18d0
! rbar =
! r0bar =

! ! * calculate Coriolis effect *
! Vt_temp = vRTP(2)
! Vp_temp = vRTP(3)
! delta = delta0*sqrt(((R_S/r0bar-0.95)/(R_S/rbar-0.95)))
! vRTP(2) = Vt_temp + (Vtt0/2d0) * RTP(1)*cos(thetabar)*sin(thetabar)*sin(RTP(3)-phibar)*exp(-(zeta/delta)**2d0)
! vRTP(3) = Vp_temp - (Vpt0/2d0) * RTP(1)*cos(thetabar)*exp(-(zeta/delta)**2d0)*(sin(RTP(2))*cos(thetabar)-cos(RTP(2))*sin(thetabar)*cos(RTP(3)-phibar))

!     ! * calculate  bouyancy velocity*
! Vr_temp = vRTP(1)
! vRTP(1) = Vr_temp + Vb0*exp(-((RTP(3)-phibar)/(sigma_phi))**2 -((RTP(2)-thetabar)/(sigma_theta))**2)

SUBROUTINE PERTURB_FLOW_center_kumar2019(rtpcpi, rtpcp, rtpcpo, dtime)

    use setup3d ! use project setup file
    IMPLICIT NONE

    double precision, intent(in) :: rtpcp(3), rtpcpi
    double precision, intent(out) :: rtpcpo(3)
    double precision, intent(in) :: dtime
    integer :: ivar

    ! *** general parameters ***
    double precision :: Vb0, R_S!, cylrad

    ! *** differential rotation parameters ***
    double precision :: omega_c, rc, c2, d1, omega, u1

    R_S = ROUTLET

    ! *** Bouyancy Velocity Parameters ***
    Vb0 = 94.5d2
    ! *** differential rotation parameters ***
    omega_c = 0.92d0
    c2 = 0.2d0
    rc = 0.7d0*R_S
    d1 = 0.15d0*R_S
    u1 = 2000d0*100d0

    ! * calculate differential rotation *
    omega = 0.5d0*(1d0 + erf((rtpcp(1) - rc)/d1))*(1d0 - omega_c - c2*cos(rtpcp(2))**2d0)! + omega_c

    rtpcpo(1) = rtpcp(1) + dtime*Vb0
    rtpcpo(2) = rtpcp(2) + 0d0
    rtpcpo(3) = rtpcp(3) + dtime*u1*omega/R_S

    if (rtpcpo(3) .gt. pi) then
        rtpcpo(3) = rtpcpo(3) - 2d0*pi
    else if (rtpcpo(3) .lt. -pi) then
        rtpcpo(3) = rtpcpo(3) + 2d0*pi
    end if

END SUBROUTINE PERTURB_FLOW_center_kumar2019

subroutine get_background_flow_kumar2019
    ! should only be run when the high memory usage version is running

    use setup3d
    implicit none

    integer :: ic, is, js, ks
    double precision :: xx(3)

    !$acc routine (background_flow_kumar2019) seq

    allocate (bgfUsp(3, N, N, N, NCELL))
    allocate (bgfUifp(3, N + 1, N, N, NCELL))
    allocate (bgfUjfp(3, N, N + 1, N, NCELL))
    allocate (bgfUkfp(3, N, N, N + 1, NCELL))
    !$acc enter data create(bgfUsp,bgfUifp,bgfUjfp,bgfUkfp)

    ! Solution Points
    !$acc  parallel loop collapse(4) present(XXsolu,bgfUsp,etasp) private(xx) async(1)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            xx(1) = XXsolu(1, is, js, ks, ic)
            xx(2) = XXsolu(2, is, js, ks, ic)
            xx(3) = XXsolu(3, is, js, ks, ic)

            call background_flow_kumar2019(xx, bgfUsp(:, is, js, ks, ic), etasp(is, js, ks, ic))

        end do
        end do
        end do
    end do

    ! i-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxi,bgfUifp,etaifp) private(xx) async(2)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N + 1

            xx(1) = XXfluxi(1, is, js, ks, ic)
            xx(2) = XXfluxi(2, is, js, ks, ic)
            xx(3) = XXfluxi(3, is, js, ks, ic)

            call background_flow_kumar2019(xx, bgfUifp(:, is, js, ks, ic), etaifp(is, js, ks, ic))

        end do
        end do
        end do
    end do

    ! j-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxj,bgfUjfp,etajfp) private(xx) async(3)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N + 1
        do is = 1, N

            xx(1) = XXfluxj(1, is, js, ks, ic)
            xx(2) = XXfluxj(2, is, js, ks, ic)
            xx(3) = XXfluxj(3, is, js, ks, ic)

            call background_flow_kumar2019(xx, bgfUjfp(:, is, js, ks, ic), etajfp(is, js, ks, ic))

        end do
        end do
        end do
    end do

    ! k-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxk,bgfUkfp,etakfp) private(xx) async(4)
    do ic = 1, NCELL
        do ks = 1, N + 1
        do js = 1, N
        do is = 1, N

            xx(1) = XXfluxk(1, is, js, ks, ic)
            xx(2) = XXfluxk(2, is, js, ks, ic)
            xx(3) = XXfluxk(3, is, js, ks, ic)

            call background_flow_kumar2019(xx, bgfUkfp(:, is, js, ks, ic), etakfp(is, js, ks, ic))

        end do
        end do
        end do
    end do
    !$acc wait

end subroutine get_background_flow_kumar2019

subroutine calc_perturb_kumar2019

    use setup3d
    IMPLICIT NONE

    integer :: ic, is, js, ks, ipert
    double precision :: xx(3)

    !$acc routine (background_flow_kumar2019) seq
    !$acc routine (PERTURB_FLOW) seq

    ! Solution Points
    !$acc parallel loop collapse(4) present(XXsolu,preUsp,etasp) private(xx) async(1)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            xx(1) = XXsolu(1, is, js, ks, ic)
            xx(2) = XXsolu(2, is, js, ks, ic)
            xx(3) = XXsolu(3, is, js, ks, ic)

            call background_flow_kumar2019(xx, preUsp(:, is, js, ks, ic), etasp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert, 1:3), BMRperturbation(ipert, 1:3), &
                                      BMRperturbation(ipert, 4), preUsp(:, is, js, ks, ic), preUsp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do

    ! i-direction flux points
    !$acc parallel loop collapse(4) present(XXfluxi,preUifp,etaifp) private(xx) async(2)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N + 1

            xx(1) = XXfluxi(1, is, js, ks, ic)
            xx(2) = XXfluxi(2, is, js, ks, ic)
            xx(3) = XXfluxi(3, is, js, ks, ic)

            call background_flow_kumar2019(xx, preUifp(:, is, js, ks, ic), etaifp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert, 1:3), BMRperturbation(ipert, 1:3), &
                                      BMRperturbation(ipert, 4), preUifp(:, is, js, ks, ic), preUifp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do

    ! j-direction flux points
    !$acc parallel loop collapse(4) present(XXfluxj,preUjfp,etajfp) private(xx) async(3)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N + 1
        do is = 1, N

            xx(1) = XXfluxj(1, is, js, ks, ic)
            xx(2) = XXfluxj(2, is, js, ks, ic)
            xx(3) = XXfluxj(3, is, js, ks, ic)

            call background_flow_kumar2019(xx, preUjfp(:, is, js, ks, ic), etajfp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert, 1:3), BMRperturbation(ipert, 1:3), &
                                      BMRperturbation(ipert, 4), preUjfp(:, is, js, ks, ic), preUjfp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do

    ! k-direction flux points
    !$acc parallel loop collapse(4) present(XXfluxk,preUkfp,etakfp) private(xx) async(4)
    do ic = 1, NCELL
        do ks = 1, N + 1
        do js = 1, N
        do is = 1, N

            xx(1) = XXfluxk(1, is, js, ks, ic)
            xx(2) = XXfluxk(2, is, js, ks, ic)
            xx(3) = XXfluxk(3, is, js, ks, ic)

            call background_flow_kumar2019(xx, preUkfp(:, is, js, ks, ic), etakfp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert, 1:3), BMRperturbation(ipert, 1:3), &
                                      BMRperturbation(ipert, 4), preUkfp(:, is, js, ks, ic), preUkfp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do
    !$acc wait

    ! call get_umax

end subroutine calc_perturb_kumar2019
