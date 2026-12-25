subroutine background_flow_karak2017(xx, vxx, eta)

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
    double precision, parameter :: v_c = 432.8d0 ! [nHz]
    double precision, parameter :: v_eq = 460.7d0 ! [nHz]
    double precision, parameter :: a_2 = -62.9d0 ! [nHz]
    double precision, parameter :: a_4 = -67.13d0 ! [nHz]
    double precision :: r_c, d ! [cm], [cm]
    double precision :: omega_c, omega_s
    double precision :: omega

    ! *** meridional velocity parameters ***
    double precision, parameter :: psi0oC = -1.9d13         ! ~19 m/s MC
    !double precision, parameter :: psi0oC = -2.1d13         ! ~21 m/s MC
    !double precision, parameter :: psi0oC = -2.5d13         ! ~25 m/s MC
    double precision, parameter :: C_rho = 1d0
    double precision, parameter :: gamma_cz = 2d0
    double precision, parameter :: gamma_s = 20d0
    double precision, parameter :: epsi = 2.0000001d0
    double precision, parameter :: beta1 = 1.5d0
    double precision, parameter :: beta2 = 1.3d0
    double precision, parameter :: gam_mc = 3.47d10
    double precision :: psi_0, r_0, R_p
    double precision :: theta
    double precision :: F1_pv, F1_pv_p, F2_pv, F2_pv_p, F3_pv, F3_pv_p
    double precision :: G1_pv, G1_pv_p, G2_pv, G2_pv_p
    double precision :: F_pv, F_pv_p
    double precision :: G_pv, G_pv_p
    double precision :: bvr, bvt
    double precision :: vRTP(3) ! [cm/s, cm/s, cm/s]

    ! *** magnetic diffusivity parameters ***
    double precision, parameter :: eta_rz = 1d9         ! cm^2/s
    double precision, parameter :: eta_cz = 5d10        ! cm^2/s
    double precision, parameter :: eta_s = 3d12         ! cm^2/s

    ! *** convert xx to RTP ***
    ! calculate radius
    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)

    ! calculate theta
    RTP(2) = acos(xx(3)/RTP(1))
    !if (RTP(2) .lt. 0.01d0) RTP(2) = 0.01d0
    !if (RTP(2) .gt. pi-0.01d0) RTP(2) = pi-0.01d0

    ! calculate phi
    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

    R_S = ROUTLET

    psi_0 = psi0oC*C_rho
    r_0 = 0.45d0*R_S/3.5d0
    R_p = 0.69d0*R_S
    
    cylrad = RTP(1)*sin(RTP(2))

    ! * temporary polar angle (theta) for mirroring profile about equator *
    if (RTP(2) > pi*0.5d0) then
        theta = (pi - RTP(2)) ! southern hemisphere
    else
        theta = RTP(2) ! northern hemisphere
    end if

    ! * calculate differential rotation *
    r_c = 0.7d0*R_S
    d = 0.05d0*R_S

    omega_s = 2d0*pi*(v_eq + a_2*cos(theta)**2d0 + a_4*cos(theta)**4d0)
    omega_c = 2d0*pi*v_c
    omega = 1d0/2d0*(1d0 + erf(2d0*(RTP(1) - r_c)/d))*(omega_s - omega_c)! + omega_c

    ! * calculate poloidal velocity *
    vRTP(3) = omega*cylrad*1E-9

    ! * calculate meridonal circulation *
    G1_pv = 1d0 - exp(-beta1*theta**epsi)
    G1_pv_p = epsi*beta1*theta*exp(-beta1*theta**epsi)

    G2_pv = 1d0 - exp(beta2*(theta-0.5d0*pi))
    G2_pv_p = -beta2*exp(beta2*(theta-0.5d0*pi))
    
    G_pv = G1_pv*G2_pv
    G_pv_p = G1_pv_p*G2_pv + G1_pv*G2_pv_p

    F1_pv = RTP(1) - R_p
    F1_pv_p = 1d0

    F2_pv = sin(pi*(RTP(1)-R_p)/(R_S-R_p))
    F2_pv_p = pi/(R_S-R_p)*cos(pi*(RTP(1)-R_p)/(R_S-R_p))

    F3_pv = exp(-((RTP(1)-r_0)/gam_mc)**2)
    F3_pv_p = -2d0*(RTP(1)-r_0)/gam_mc**2*F3_pv

    F_pv = F1_pv*F2_pv*F3_pv
    F_pv_p = F1_pv_p*F2_pv*F3_pv + F1_pv*F2_pv_p*F3_pv + F1_pv*F2_pv*F3_pv_p

    bvr = F_pv*G_pv_p
    bvt = G_pv*F_pv_p

    ! * flip bvt for mirroring profile about equator *
    if (RTP(2) > pi*0.5d0) bvt = -bvt ! southern hemisphere

    ! * calculate cylrad & rho *
    cylrad = RTP(1)*sin(theta)
    rho = C_rho*(R_S/RTP(1) - 0.95d0)**1.5d0

    ! * calculate meridional velocity *
    if (abs(cylrad) .lt. 1d-5) then
        !print*, 'RTP: ',RTP(:)
        stop
        vRTP(1) = 0d0
        vRTP(2) = 0d0
    else
        vRTP(1) = psi_0/(rho*RTP(1)*cylrad)*bvr
        vRTP(2) = -psi_0/(rho*cylrad)*bvt
    end if

    ! *** calculate turbulent pumping ***

    vRTP(1) = vRTP(1) - gamma_cz*0.5d0*(1d0 + erf((RTP(1)-0.725d0*R_S)/(0.01d0*R_S)))&
                      - gamma_s *0.5d0*(1d0 + erf((RTP(1)-0.9d0  *R_S)/(0.02d0*R_S)))


    ! * calculate magnetic diffusivity *
        
    ! Karak and Miesch 2017
    ! eta = eta_urz - eta_urz*0.5d0*(1d0 + erf((RTP(1)-0.625d0*R_S)/(0.02d0  *R_S))) &
    !         + eta_rz + eta_cz*0.5d0*(1d0 + erf((RTP(1)-0.715d0*R_S)/(0.0125d0*R_S))) &
    !                 + eta_s *0.5d0*(1d0 + erf((RTP(1)-0.956d0*R_S)/(0.025d0 *R_S)))

    ! Yeates and Munoz 2013
    ! eta = eta_rz + (eta_cz - eta_rz)*0.5d0*(1d0 + erf((RTP(1)-0.71d0*R_S)/(0.03d0*R_S))) &
    !             + (eta_s - eta_cz - eta_rz)*0.5d0*(1d0 + erf((RTP(1)-0.95d0*R_S)/(0.025d0 *R_S)))

    ! Combination
    eta = eta_rz + (eta_cz - eta_rz)*0.5d0*(1d0+erf((RTP(1)-0.715d0*R_S)/(0.0125d0*R_S))) &
            + (eta_s - eta_cz - eta_rz)*0.5d0*(1d0 + erf((RTP(1)-0.956d0*R_S)/(0.025d0*R_S)))

    ! ** convert spherical velocity to cartesian velocity (for plotting) **
    vxx(1) = vRTP(1)*sin(RTP(2))*cos(RTP(3)) + vRTP(2)*cos(RTP(2))*cos(RTP(3)) - vRTP(3)*sin(RTP(3))
    vxx(2) = vRTP(1)*sin(RTP(2))*sin(RTP(3)) + vRTP(2)*cos(RTP(2))*sin(RTP(3)) + vRTP(3)*cos(RTP(3))
    vxx(3) = vRTP(1)*cos(RTP(2)) - vRTP(2)*sin(RTP(2))

    ! vxx(:) = vrtp(:)

    ! to convert cartesian to spherical velocity
    ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
    ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
    ! vRTP(3) = vxx(2)*cos(RTP(3)) - vxx(1)*sin(RTP(3))

end subroutine background_flow_karak2017

SUBROUTINE PERTURB_FLOW_center_karak2017(rtpcpi, rtpcp, rtpcpo, dtime)

    use setup3d ! use project setup file
    IMPLICIT NONE

    double precision, intent(in) :: rtpcp(3), rtpcpi
    double precision, intent(out) :: rtpcpo(3)
    double precision, intent(in) :: dtime

    ! *** general parameters ***
    double precision :: u0, R_S

    ! *** differential rotation parameters ***
    double precision, parameter :: v_c = 432.8d0 ! [nHz]
    double precision, parameter :: v_eq = 460.7d0 ! [nHz]
    double precision, parameter :: a_2 = -62.9d0 ! [nHz]
    double precision, parameter :: a_4 = -67.13d0 ! [nHz]
    double precision :: r_c, d ! [cm], [cm]
    double precision :: omega_c, omega_s
    double precision :: omega

    R_S = ROUTLET

    u0 = (R_S - rtpcpi)/(25d0*secondsInDay)

    ! * calculate differential rotation *
    r_c = 0.7d0*R_S
    d = 0.05d0*R_S

    omega_s = 2d0*pi*(v_eq + a_2*cos(RTPcp(2))**2d0 + a_4*cos(RTPcp(2))**4d0)
    omega_c = 2d0*pi*v_c
    omega = 1d0/2d0*(1d0 + erf(2d0*(RTPcp(1) - r_c)/d))*(omega_s - omega_c)! + omega_c
    omega = omega*1E-9

    rtpcpo(1) = rtpcp(1) + dtime*u0
    rtpcpo(2) = rtpcp(2) + 0d0
    rtpcpo(3) = rtpcp(3) + dtime*omega

    if (rtpcpo(3) .gt. pi) then
        rtpcpo(3) = rtpcpo(3) - 2d0*pi
    else if (rtpcpo(3) .lt. -pi) then
        rtpcpo(3) = rtpcpo(3) + 2d0*pi
    end if

END SUBROUTINE PERTURB_FLOW_center_karak2017



subroutine get_background_flow_karak2017
    ! should only be run when the high memory usage version is running

    use setup3d
    implicit none

    integer :: ic, is, js, ks
    double precision :: xx(3)

    !$acc routine (background_flow_karak2017) seq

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

            call background_flow_karak2017(xx, bgfUsp(:, is, js, ks, ic), etasp(is, js, ks, ic))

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

            call background_flow_karak2017(xx, bgfUifp(:, is, js, ks, ic), etaifp(is, js, ks, ic))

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

            call background_flow_karak2017(xx, bgfUjfp(:, is, js, ks, ic), etajfp(is, js, ks, ic))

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

            call background_flow_karak2017(xx, bgfUkfp(:, is, js, ks, ic), etakfp(is, js, ks, ic))

        end do
        end do
        end do
    end do
    !$acc wait

end subroutine get_background_flow_karak2017

subroutine calc_perturb_karak2017

    use setup3d
    IMPLICIT NONE

    integer :: ic, is, js, ks, ipert
    double precision :: xx(3)

    !$acc routine (background_flow_karak2017) seq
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

            call background_flow_karak2017(xx, preUsp(:, is, js, ks, ic), etasp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert,1:3), BMRperturbation(ipert,1:3), &
                    BMRperturbation(ipert,4), preUsp(:, is, js, ks, ic), preUsp(:, is, js, ks, ic))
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

            call background_flow_karak2017(xx, preUifp(:, is, js, ks, ic), etaifp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert,1:3), BMRperturbation(ipert,1:3), &
                    BMRperturbation(ipert,4), preUifp(:, is, js, ks, ic), preUifp(:, is, js, ks, ic))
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

            call background_flow_karak2017(xx, preUjfp(:, is, js, ks, ic), etajfp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert,1:3), BMRperturbation(ipert,1:3), &
                    BMRperturbation(ipert,4), preUjfp(:, is, js, ks, ic), preUjfp(:, is, js, ks, ic))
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

            call background_flow_karak2017(xx, preUkfp(:, is, js, ks, ic), etakfp(is, js, ks, ic))

            do ipert = 1, numpert
                if (BMRperturbation(ipert, 5) .le. currentDay .and. currentDay .le. BMRperturbation(ipert, 5) + 25.d0) then
                    call PERTURB_FLOW(xx, rtpci(ipert,1:3), BMRperturbation(ipert,1:3), &
                    BMRperturbation(ipert,4), preUkfp(:, is, js, ks, ic), preUkfp(:, is, js, ks, ic))
                end if
            end do

        end do
        end do
        end do
    end do
    !$acc wait

    ! call get_umax

end subroutine calc_perturb_karak2017
