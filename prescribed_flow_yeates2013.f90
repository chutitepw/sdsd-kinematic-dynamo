subroutine background_flow_yeates2013(xx, vxx, eta)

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

    ! *** differential rotation parameters ***
    double precision, parameter :: omega_c = 2.71434d-6 ! angular vel of core
    double precision, parameter :: omega_p = 2.07345d-6 ! angular vel of poles
    double precision, parameter :: omega_e = 2.9531d-6  ! angular vel of equator
    double precision, parameter :: c_rot = 0.483d0      ! surface rotation profile
    double precision :: R_0, Del_0
    double precision :: omega

    ! *** meridional velocity parameters ***
    double precision, parameter :: v_0 = 1.4d14         ! not specified in paper
    double precision, parameter :: gam_mc = 3.47d10
    double precision :: R_p, R_1
    double precision :: theta
    double precision :: F1_pv, F1_pv_p, F2_pv, F2_pv_p, F3_pv, F3_pv_p
    double precision :: G1_pv, G1_pv_p, G2_pv, G2_pv_p
    double precision :: F_pv, F_pv_p
    double precision :: G_pv, G_pv_p
    double precision :: bvr, bvt
    double precision :: vRTP(3) ! [cm/s, cm/s, cm/s]

    ! *** turbulent pumping parameters ***
    double precision, parameter :: gam_tp = 100d0 ! [cm/s]
    double precision :: R_2, Del_2, R_3, Del_3, R_4, Del_4, Del_5

    ! *** magnetic diffusivity parameters ***
    double precision, parameter :: eta_c = 1d8      ! cm^2/s
    double precision, parameter :: eta_s = 6d12     ! cm^2/s
    double precision, parameter :: eta_0 = 1.6d11   ! cm^2/s
    double precision :: R_5, Del_6, R_6, Del_7

    ! *** convert xx to RTP ***
    ! calculate radius
    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)

    ! calculate theta
    RTP(2) = acos(xx(3)/RTP(1))

    ! calculate phi
    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

    R_S = ROUTLET

    ! *** differential rotation parameters ***
    R_0 = 0.7d0*R_S
    Del_0 = 0.025d0*R_S

    ! *** meridional velocity parameters ***
    R_p = 0.62d0*R_S
    R_1 = 0.1125d0*R_S

    ! *** turbulent velocity parameters ***
    R_2 = 0.71d0*R_S
    Del_2 = 0.015d0*R_S
    R_3 = 0.875d0*R_S
    Del_3 = 0.075d0*R_S
    R_4 = 0.975d0*R_S
    Del_4 = 0.1d0*R_S
    Del_5 = 0.25d0*R_S

    ! *** magnetic diffusivity parameters ***
    R_5 = 0.71d0*R_S
    Del_6 = 0.03d0*R_S
    R_6 = 0.95d0*R_S
    Del_7 = 0.025d0*R_S

    ! *** calculate prescribed flow ***

    ! * temporary polar angle (theta) for mirroring profile about equator *
    if (RTP(2) > pi*0.5d0) then
        theta = (pi - RTP(2)) ! southern hemisphere
    else
        theta = RTP(2) ! northern hemisphere
    end if

    cylrad = RTP(1)*sin(RTP(2))
    ! * calculate differential rotation *
    omega = 0.5d0*(1d0 + erf((RTP(1) - R_0)/Del_0))* &
            (omega_e - omega_c + (omega_p - omega_e)* &
            (c_rot*(cos(RTP(2))**2) + (1d0 - c_rot)*(cos(RTP(2))**4)))! + omega_c - 2.6d-6

    ! * calculate poloidal velocity *
    vRTP(3) = omega*cylrad!/(2d0*pi)

    ! * calculate meridonal circulation *
    G1_pv = 1d0 - exp(-1.5d0*theta**2)
    G1_pv_p = 2d0*1.5d0*theta*exp(-1.5d0*theta**2)

    G2_pv = 1d0 - exp(1.8d0*(theta-0.5d0*pi))
    G2_pv_p = -1.8d0*exp(1.8d0*(theta-0.5d0*pi))
    
    G_pv = G1_pv*G2_pv
    G_pv_p = G1_pv_p*G2_pv + G1_pv*G2_pv_p

    F1_pv = RTP(1) - R_p
    F1_pv_p = 1d0

    F2_pv = sin(pi*(RTP(1)-R_p)/(R_S-R_p))
    F2_pv_p = pi/(R_S-R_p)*cos(pi*(RTP(1)-R_p)/(R_S-R_p))

    F3_pv = exp(-((RTP(1)-R_1)/gam_mc)**2)
    F3_pv_p = -2d0*(RTP(1)-R_1)/gam_mc**2*F3_pv

    F_pv = F1_pv*F2_pv*F3_pv
    F_pv_p = F1_pv_p*F2_pv*F3_pv + F1_pv*F2_pv_p*F3_pv + F1_pv*F2_pv*F3_pv_p

    bvr = F_pv*G_pv_p
    bvt = G_pv*F_pv_p

    ! * flip bvt for mirroring profile about equator *
    if (RTP(2) > pi*0.5d0) bvt = -bvt ! southern hemisphere

    ! * calculate cylrad & rho *
    cylrad = RTP(1)*sin(theta)
    rho = (R_S/RTP(1) - 0.95d0)**1.5d0

    ! * calculate meridional velocity *
    if (abs(cylrad) .lt. 1d-5) then
        vRTP(1) = -v_0/(7.633d0*rho*RTP(1)*RTP(1))*F_pv*(2d0*1.5d0*(1d0-exp(-1.8d0*0.5d0*pi)))
        vRTP(2) = 0d0
    else
        vRTP(1) = -v_0/(7.633d0*rho*RTP(1)*cylrad)*bvr
        vRTP(2) = v_0/(7.633d0*rho*cylrad)*bvt
    end if

    ! *** calculate turbulent pumping ***

    vRTP(1) = vRTP(1) - gam_tp*0.25d0*(tanh((RTP(1) - R_2)/Del_2) - tanh((RTP(1) - R_4)/Del_4))* &
              (1d0 + exp((RTP(1) - R_2)**2/Del_5**2)*abs(cos(RTP(2))))
    vRTP(2) = vRTP(2) + gam_tp*(tanh((RTP(1) - R_2)/Del_2) - tanh((RTP(1) - R_3)/Del_3))*(sin(RTP(2))**4)*cos(RTP(2))

    ! * calculate magnetic diffusivity *
    eta = eta_c + (eta_0 - eta_c)*0.5d0*(1d0 + erf((RTP(1) - R_5)/Del_6)) + &
          (eta_s - eta_0 - eta_c)*0.5d0*(1d0 + erf((RTP(1) - R_6)/Del_7))

    if (eta.lt.0d0) then
        print*, "eta: ", eta
        print*, "RTP(1): ", RTP(1)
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

end subroutine background_flow_yeates2013

SUBROUTINE PERTURB_FLOW_center_yeates2013(rtpcpi, rtpcp, rtpcpo, dtime)

    use setup3d ! use project setup file
    IMPLICIT NONE

    double precision, intent(in) :: rtpcp(3), rtpcpi
    double precision, intent(out) :: rtpcpo(3)
    double precision, intent(in) :: dtime

    ! *** general parameters ***
    double precision :: theta, u0, R_S!, cylrad

    ! *** differential rotation parameters ***
    double precision, parameter :: omega_c = 2.71434d-6 ! angular vel of core
    double precision, parameter :: omega_p = 2.07345d-6 ! angular vel of poles
    double precision, parameter :: omega_e = 2.9531d-6  ! angular vel of equator
    double precision, parameter :: c_rot = 0.483d0      ! surface rotation profile
    double precision :: R_0, Del_0
    double precision :: omega

    R_S = ROUTLET

    ! *** poloidal velocity parameters ***
    R_0 = 0.7d0*R_S
    Del_0 = 0.025d0*R_S
    u0 = (R_S - rtpcpi)/(25d0*secondsInDay)

    ! cylrad = rtpcp(1)*sin(rtpcp(2))

    ! * calculate differential rotation *
    omega = 0.5d0*(1d0 + erf((RTPcp(1) - R_0)/Del_0))* &
            (omega_e - omega_c + (omega_p - omega_e)* &
            (c_rot*(cos(RTPcp(2))**2) + (1d0 - c_rot)*(cos(RTPcp(2))**4)))! + omega_c - 2.6d-6

    rtpcpo(1) = rtpcp(1) + dtime*u0
    rtpcpo(2) = rtpcp(2) + 0d0
    rtpcpo(3) = rtpcp(3) + dtime*omega!*cylrad

    if (rtpcpo(3) .gt. pi) then
        rtpcpo(3) = rtpcpo(3) - 2d0*pi
    else if (rtpcpo(3) .lt. -pi) then
        rtpcpo(3) = rtpcpo(3) + 2d0*pi
    end if

END SUBROUTINE PERTURB_FLOW_center_yeates2013



subroutine get_background_flow_yeates2013
    ! should only be run when the high memory usage version is running

    use setup3d
    implicit none

    integer :: ic, is, js, ks
    double precision :: xx(3)

    !$acc routine (background_flow_yeates2013) seq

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

            call background_flow_yeates2013(xx, bgfUsp(:, is, js, ks, ic), etasp(is, js, ks, ic))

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

            call background_flow_yeates2013(xx, bgfUifp(:, is, js, ks, ic), etaifp(is, js, ks, ic))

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

            call background_flow_yeates2013(xx, bgfUjfp(:, is, js, ks, ic), etajfp(is, js, ks, ic))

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

            call background_flow_yeates2013(xx, bgfUkfp(:, is, js, ks, ic), etakfp(is, js, ks, ic))

        end do
        end do
        end do
    end do
    !$acc wait

end subroutine get_background_flow_yeates2013

subroutine calc_perturb_yeates2013

    use setup3d
    IMPLICIT NONE

    integer :: ic, is, js, ks, ipert
    double precision :: xx(3)

    !$acc routine (background_flow_yeates2013) seq
    !$acc routine (PERTURB_FLOW) seq

    ! Solution Points
    !$acc  parallel loop collapse(4) present(XXsolu,preUsp,etasp) private(xx) async(1)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            xx(1) = XXsolu(1, is, js, ks, ic)
            xx(2) = XXsolu(2, is, js, ks, ic)
            xx(3) = XXsolu(3, is, js, ks, ic)

            call background_flow_yeates2013(xx, preUsp(:, is, js, ks, ic), etasp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert,1:3), BMRperturbation(ipert,1:3), BMRperturbation(ipert,4), preUsp(:, is, js, ks, ic), preUsp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do

    ! i-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxi,preUifp,etaifp) private(xx) async(2)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N + 1

            xx(1) = XXfluxi(1, is, js, ks, ic)
            xx(2) = XXfluxi(2, is, js, ks, ic)
            xx(3) = XXfluxi(3, is, js, ks, ic)

            call background_flow_yeates2013(xx, preUifp(:, is, js, ks, ic), etaifp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert,1:3), BMRperturbation(ipert,1:3), BMRperturbation(ipert,4), preUifp(:, is, js, ks, ic), preUifp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do

    ! j-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxj,preUjfp,etajfp) private(xx) async(3)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N + 1
        do is = 1, N

            xx(1) = XXfluxj(1, is, js, ks, ic)
            xx(2) = XXfluxj(2, is, js, ks, ic)
            xx(3) = XXfluxj(3, is, js, ks, ic)

            call background_flow_yeates2013(xx, preUjfp(:, is, js, ks, ic), etajfp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert,1:3), BMRperturbation(ipert,1:3), BMRperturbation(ipert,4), preUjfp(:, is, js, ks, ic), preUjfp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do

    ! k-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxk,preUkfp,etakfp) private(xx) async(4)
    do ic = 1, NCELL
        do ks = 1, N + 1
        do js = 1, N
        do is = 1, N

            xx(1) = XXfluxk(1, is, js, ks, ic)
            xx(2) = XXfluxk(2, is, js, ks, ic)
            xx(3) = XXfluxk(3, is, js, ks, ic)

            call background_flow_yeates2013(xx, preUkfp(:, is, js, ks, ic), etakfp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert,1:3), BMRperturbation(ipert,1:3), BMRperturbation(ipert,4), preUkfp(:, is, js, ks, ic), preUkfp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do
    !$acc wait

    ! call get_umax
end subroutine calc_perturb_yeates2013
