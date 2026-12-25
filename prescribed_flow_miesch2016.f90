subroutine background_flow_miesch2016(xx, vxx, eta)

    use setup3d
    implicit none

    !$acc routine seq

    double precision, intent(in) :: xx(3)
    double precision, intent(out) :: vxx(3), eta ! [cm/s, cm/s, cm/s], [nHz], [cm^2s^-1]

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
    double precision, parameter :: L = 1.09d10 ! [cm]
    double precision :: r_tilde, R_S_tilde ! [nondimensional]
    double precision, parameter :: psi_0 = -4.32d13 ! [cm^2s^-1]
    double precision, parameter :: th_0 = 0d0 ! [rad]
    double precision :: r_b, r_0 ! [nondimensional]
    double precision, parameter :: gamma = 3d0 ! [unitless]
    double precision, parameter :: beta_1 = 0.1d0 ! [unitless]
    double precision, parameter :: beta_2 = 0.3d0 ! [unitless]
    double precision, parameter :: epsilon = 2d0 + 10d-8 ! [unitless]
    double precision :: theta
    double precision :: f1_preVel, f1_preVel_prime, f2_preVel, f2_preVel_prime
    double precision :: h1_preVel, h1_preVel_prime, dh1_preVel_dth, h2_preVel, h2_preVel_prime, dh2_preVel_dth
    double precision :: fmc, fmc_prime
    double precision :: hmc, hmc_prime, dhmc_dth
    double precision :: bvr, bvt
    double precision :: vRTP(3) ! [cm/s, cm/s, cm/s]

    ! *** magnetic diffusivity parameters ***
    double precision, parameter :: eta_c = 1d9 ! [cm^2s^-1]
    double precision, parameter :: eta_mid = 5d10 ! [cm^2s^-1]
    double precision :: r_da, d_a ! [cm], [cm]
    double precision, parameter :: eta_top = 3d12 ! [cm^2s^-1]
    double precision :: r_db, d_b ! [cm], [cm]

    ! *** convert xx to RTP ***
    !   calculate radius
    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)

    !   calculate theta
    RTP(2) = acos(xx(3)/RTP(1))

    !   calculate phi
    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))
    ! *** end convert xx to RTP ***

    R_S = ROUTLET

    ! *** poloidal velocity parameters ***
    r_c = 0.7d0*R_S
    d = 0.05d0*R_S

    ! *** meridional velocity parameters ***
    R_S_tilde = R_S/L
    r_b = 0.69d0*R_S_tilde
    r_0 = (R_S_tilde - r_b)/5d0

    ! *** magnetic diffusivity parameters ***
    r_da = 0.725d0*R_S
    d_a = 0.0125d0*R_S
    r_db = 0.956d0*R_S
    d_b = 0.05d0*R_S

    ! *** calculate prescribed flow ***
    ! * nondimentionalize raidus *
    r_tilde = RTP(1)/L

    ! * temporary polar angle (theta) for mirroring profile about equator *
    if (RTP(2) > pi/2d0) then
        theta = (pi - RTP(2)) ! southern hemisphere
    else
        theta = RTP(2) ! northern hemisphere
    end if

    ! * calculate cylrad & rho *
    cylrad = RTP(1)*sin(RTP(2))
    rho = (R_S/RTP(1) - 0.97d0)**1.5d0

    ! * calculate differential rotation *
    omega_s = 2d0*pi*(v_eq + a_2*cos(theta)**2d0 + a_4*cos(theta)**4d0)
    omega_c = 2d0*pi*v_c
    omega = 1d0/2d0*(1d0 + erf(2d0*(RTP(1) - r_c)/d))*(omega_s - omega_c)! + omega_c

    ! * calculate toroidal velocity *
    vRTP(3) = cylrad*omega*1E-9

    ! * calculate fmc & fmc_prime *
    f1_preVel = sin(pi*(r_tilde - r_b)/(R_S_tilde - r_b))
    f1_preVel_prime = pi*cos(pi*(r_tilde - r_b)/(R_S_tilde - r_b))/(R_S_tilde - r_b)

    f2_preVel = exp(-((r_tilde - r_0)/gamma)**2d0)
    f2_preVel_prime = -2d0*(r_tilde - r_0)/gamma**2d0*f2_preVel

    fmc = f1_preVel*f2_preVel
    fmc_prime = f1_preVel_prime*f2_preVel + f1_preVel*f2_preVel_prime

    ! * calculate hmc & hmc_prime & dhmc_dth
    h1_preVel = 1d0 - exp(-beta_1*r_tilde*theta**epsilon)
    h1_preVel_prime = beta_1*theta**epsilon*exp(-beta_1*r_tilde*theta**epsilon)
    dh1_preVel_dth = beta_1*epsilon*r_tilde*theta**(epsilon - 1d0)*exp(-beta_1*r_tilde*theta**epsilon)

    h2_preVel = 1d0 - exp(beta_2*r_tilde*(theta - pi/2d0))
    h2_preVel_prime = -beta_2*(theta - pi/2d0)*exp(beta_2*r_tilde*(theta - pi/2d0))
    dh2_preVel_dth = -beta_2*r_tilde*exp(beta_2*r_tilde*(theta - pi/2d0))

    hmc = h1_preVel*h2_preVel
    hmc_prime = h1_preVel_prime*h2_preVel + h1_preVel*h2_preVel_prime
    dhmc_dth = dh1_preVel_dth*h2_preVel + h1_preVel*dh2_preVel_dth

    ! * calculate bvr & bvt *
    bvr = fmc*(hmc + (theta - th_0)*dhmc_dth)
    bvt = (theta - th_0)*(fmc_prime*hmc + fmc*hmc_prime)

    ! * flip bvt for mirroring profile about equator *
    if (RTP(2) > pi/2d0) bvt = -bvt ! southern hemisphere

    ! * calculate meridional velocity *
    cylrad = RTP(1)*sin(theta)
    if (abs(cylrad) .lt. 1d-5) then
        vRTP(1) = 0d0
        vRTP(2) = 0d0
    else
        vRTP(1) = psi_0/(rho*r_tilde*cylrad)*bvr
        vRTP(2) = -psi_0/(rho*cylrad)*bvt
    end if

    vRTP(1) = vRTP(1)*0.5d0*(1d0 + erf(2d0*(RTP(1) - r_c)/d))
    vRTP(2) = vRTP(2)*0.5d0*(1d0 + erf(2d0*(RTP(1) - r_c)/d))

    ! * calculate magnetic diffusivity *
    eta = eta_c + eta_mid/2d0*(1d0 + erf(2d0*(RTP(1) - r_da)/d_a)) + eta_top/2d0*(1d0 + erf(2d0*(RTP(1) - r_db)/d_b))

    ! vout(1:3) = vRTP(1:3)

    ! ** convert spherical velocity to cartesian velocity **
    vxx(1) = vRTP(1)*sin(RTP(2))*cos(RTP(3)) + vRTP(2)*cos(RTP(2))*cos(RTP(3)) - vRTP(3)*sin(RTP(3))
    vxx(2) = vRTP(1)*sin(RTP(2))*sin(RTP(3)) + vRTP(2)*cos(RTP(2))*sin(RTP(3)) + vRTP(3)*cos(RTP(3))
    vxx(3) = vRTP(1)*cos(RTP(2)) - vRTP(2)*sin(RTP(2))

    ! to convert cartesian to spherical velocity
    ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
    ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
    ! vRTP(3) = vxx(2)*cos(RTP(3)) - vxx(1)*sin(RTP(3))

end subroutine background_flow_miesch2016

SUBROUTINE PERTURB_FLOW_center_miesch2016(rtpcpi, rtpcp, rtpcpo, dtime)

    use setup3d ! use project setup file
    IMPLICIT NONE

    double precision, intent(in) :: rtpcp(3), rtpcpi
    double precision, intent(out) :: rtpcpo(3)
    double precision, intent(in) :: dtime

    ! *** general parameters ***
    double precision :: theta, u0, R_S!, cylrad

    ! *** poloidal velocity parameters ***
    double precision, parameter :: v_c = 432.8d0 ! [nHz]
    double precision, parameter :: v_eq = 460.7d0 ! [nHz]
    double precision, parameter :: a_2 = -62.9d0 ! [nHz]
    double precision, parameter :: a_4 = -67.13d0 ! [nHz]
    double precision :: r_c, d ! [cm], [cm]
    double precision :: omega_c, omega_s, Angular_Velocity
    double precision :: omega ! [nHz]

    R_S = ROUTLET

    ! *** poloidal velocity parameters ***
    r_c = 0.7d0*R_S
    d = 0.05d0*R_S
    omega_c = 2d0*pi*v_c
    u0 = (R_S - rtpcpi)/(25d0*secondsInDay)

    !cylrad = rtpcp(1)*sin(rtpcp(2))

    ! * calculate differential rotation *
    omega_s = 2d0*pi*(v_eq + a_2*cos(rtpcp(2))**2d0 + a_4*cos(rtpcp(2))**4d0)
    omega = 1d0/2d0*(1d0 + erf(2d0*(rtpcp(1) - r_c)/d))*(omega_s - omega_c)! + omega_c

    rtpcpo(1) = rtpcp(1) + dtime*u0
    rtpcpo(2) = rtpcp(2) + 0d0
    rtpcpo(3) = rtpcp(3) + dtime*omega/(2d0*pi)*1E-9

    if (rtpcpo(3) .gt. pi) then
        rtpcpo(3) = rtpcpo(3) - 2d0*pi
    else if (rtpcpo(3) .lt. -pi) then
        rtpcpo(3) = rtpcpo(3) + 2d0*pi
    end if

END SUBROUTINE PERTURB_FLOW_center_miesch2016



subroutine get_background_flow_miesch2016
    ! should only be run when the high memory usage version is running
    
        use setup3d
        implicit none
    
        integer :: ic, is, js, ks
        double precision :: xx(3)
    
        !$acc routine (background_flow_miesch2016) seq
    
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
    
                call background_flow_miesch2016(xx, bgfUsp(:, is, js, ks, ic), etasp(is, js, ks, ic))
    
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
    
                call background_flow_miesch2016(xx, bgfUifp(:, is, js, ks, ic), etaifp(is, js, ks, ic))
    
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
    
                call background_flow_miesch2016(xx, bgfUjfp(:, is, js, ks, ic), etajfp(is, js, ks, ic))
    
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
    
                call background_flow_miesch2016(xx, bgfUkfp(:, is, js, ks, ic), etakfp(is, js, ks, ic))
    
            end do
            end do
            end do
        end do
        !$acc wait
    
    end subroutine get_background_flow_miesch2016

subroutine calc_perturb_miesch2016

    use setup3d
    IMPLICIT NONE

    integer :: ic, is, js, ks, ipert
    double precision :: xx(3)

    !$acc routine (background_flow_miesch2016) seq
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

            call background_flow_miesch2016(xx, preUsp(:, is, js, ks, ic), etasp(is, js, ks, ic))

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

            call background_flow_miesch2016(xx, preUifp(:, is, js, ks, ic), etaifp(is, js, ks, ic))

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

            call background_flow_miesch2016(xx, preUjfp(:, is, js, ks, ic), etajfp(is, js, ks, ic))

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

            call background_flow_miesch2016(xx, preUkfp(:, is, js, ks, ic), etakfp(is, js, ks, ic))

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

end subroutine calc_perturb_miesch2016
