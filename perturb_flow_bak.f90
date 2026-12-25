SUBROUTINE PERTURB_FLOW(xx, rtpcpi, rtpcp, velradin, vxxin, vxx) !KUMAR 2019

    use setup3d ! use project setup file
    IMPLICIT NONE

    !$acc routine seq

    double precision, intent(in) :: xx(3), rtpcp(3), rtpcpi(3), velradin, vxxin(3)
    double precision, intent(out) :: vxx(3) ! [cm/s, cm/s, cm/s]

    ! *** coordinate transformation parameters ***
    double precision :: RTP(3)  ! spherical coordinates

    ! *** general parameters ***
    double precision :: R_S

    ! *** velocity perturbation parameters ***
    double precision :: velpet(3)
    double precision :: sigma_theta, sigma_phi !theta=[-35,35], phi = [0,360] randomly selected points
    double precision :: Vb0

    ! *** Coriolis Force ***
    double precision :: Vtt0, Vpt0
    double precision :: delta, zeta, delta0
    double precision :: omega0

    integer :: ivar
    
    ! *** convert xx to RTP ***
    !   calculate radius
    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)

    !   calculate theta
    RTP(2) = acos(xx(3)/RTP(1))

    !   calculate phi
    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))
    ! *** end convert xx to RTP ***

    R_S = ROUTLET

    ! *** Bouyancy Velocity Parameters ***
    Vb0 = 94.5d2
    sigma_phi = 5.0d0*pi/180d0!in rad
    sigma_theta = 5.0d0*pi/180d0 !in rad

    ! *** Coriolis Parameters ***
    omega0 = 0.08d-5
    delta0 = 5d0*pi*0.7d0*R_S/180d0
    Vtt0 = omega0
    Vpt0 = omega0
    zeta = sqrt(RTP(1)**2d0 + rtpcp(1)**2d0 - &
                2d0*RTP(1)*rtpcp(1)*(sin(RTP(2))*sin(rtpcp(2))*cos(RTP(3) - rtpcp(3)) + &
                                     cos(RTP(2))*cos(rtpcp(2))))

    ! * calculate  bouyancy velocity*
    velpet(1) = Vb0*exp(-((RTP(3) - rtpcp(3))/(sigma_phi))**2 - ((RTP(2) - rtpcp(2))/(sigma_theta))**2)

    ! * calculate Coriolis effect *
    delta = delta0*sqrt(((R_S/rtpcpi(1) - 0.95)/(R_S/rtpcp(1) - 0.95)))
    velpet(2) = (Vtt0/2d0)*RTP(1)*cos(rtpcp(2))*sin(rtpcp(2))*sin(RTP(3) - rtpcp(3))*exp(-(zeta/delta)**2d0)
    velpet(3) = -(Vpt0/2d0)*RTP(1)*cos(rtpcp(2))*exp(-(zeta/delta)**2d0)* &
                (sin(RTP(2))*cos(rtpcp(2)) - cos(RTP(2))*sin(rtpcp(2))*cos(RTP(3) - rtpcp(3)))

    ! velpet(:) = velpet(:) * 0.5d0*(erf((RTP(1)-0.705d0*R_S)/(0.002d0*R_S))-erf((RTP(1)-1d0*R_S)/(0.0038d0*R_S)))
    if (bndperturb .eq. 1) then
        velpet(:) = velpet(:)*0.5d0*(erf((RTP(1) - plbp*R_S)/(plbw*R_S)) - erf((RTP(1) - pubp*R_S)/(pubw*R_S)))     ! plbp: pert lower bound point, plbw: pert lower bound width, def in QUAD.INP
    end if

    ! ** convert spherical velocity to cartesian velocity **
    vxx(1) = vxxin(1) + velpet(1)*sin(RTP(2))*cos(RTP(3)) + velpet(2)*cos(RTP(2))*cos(RTP(3)) - velpet(3)*sin(RTP(3))
    vxx(2) = vxxin(2) + velpet(1)*sin(RTP(2))*sin(RTP(3)) + velpet(2)*cos(RTP(2))*sin(RTP(3)) + velpet(3)*cos(RTP(3))
    vxx(3) = vxxin(3) + velpet(1)*cos(RTP(2)) - velpet(2)*sin(RTP(2))

    ! to convert cartesian to spherical velocity
    ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
    ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
    ! vRTP(3) = vxx(2)*cos(RTP(3)) - vxx(1)*sin(RTP(3))

END SUBROUTINE PERTURB_FLOW

! SUBROUTINE PERTURB_FLOW(xx, rtpcpi, rtpcp, velradin, vxxin, vxx) !Meisch

!     use setup3d ! use project setup file
!     IMPLICIT NONE

!     !$acc routine seq

!     double precision, intent(in) :: xx(3), rtpcp(3), rtpcpi(3), velradin, vxxin(3)
!     double precision, intent(out) :: vxx(3) ! [cm/s, cm/s, cm/s]

!     ! *** coordinate transformation parameters ***
!     double precision :: RTP(3)  ! spherical coordinates

!     ! *** general parameters ***
!     double precision :: R_S

!     ! *** velocity perturbation parameters ***
!     double precision, parameter :: omega0 = 0.08d-5
!     double precision :: dist, u0, velrad, omega1, u0div, expdist
!     double precision :: velpet(3), velpetDiv(3), divdir(3), veldivmag
!     double precision :: veldamp, bb, wb, bt, wt

!     bb = 0.73d0; wb = 0.01d0; bt = 1d0; wt = 0.01d0;

!     ! *** convert xx to RTP ***
!     !   calculate radius
!     RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)

!     !   calculate theta
!     RTP(2) = acos(xx(3)/RTP(1))

!     !   calculate phi
!     RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))
!     ! *** end convert xx to RTP ***

!     R_S = ROUTLET

!     ! *** velocity perturbation parameters ***
!     dist = sqrt(rtp(1)**2 + rtpcp(1)**2 - &
!                 2d0*rtp(1)*rtpcp(1)*(sin(rtp(2))*sin(rtpcp(2))*cos(rtp(3) - rtpcp(3)) + &
!                                      cos(rtp(2))*cos(rtpcp(2))))
!     u0 = (R_S - rtpcpi(1))/(25d0*secondsInDay)
!     velrad = velradin*sqrt((R_S/rtpcpi(1) - 0.95d0)/(R_S/rtpcp(1) - 0.95d0))
!     omega1 = -omega0*cos(rtpcp(2))
!     u0div = u0/(2d0*(rtpcp(1)/R_S)**2*(R_S/rtpcp(1) - 0.95d0))
!     expdist = exp(-dist**2/velrad**2)
!     divdir(1) = (rtp(1)*sin(rtp(2))*cos(rtp(3)) - rtpcp(1)*sin(rtpcp(2))*cos(rtpcp(3)))/dist
!     divdir(2) = (rtp(1)*sin(rtp(2))*sin(rtp(3)) - rtpcp(1)*sin(rtpcp(2))*sin(rtpcp(3)))/dist
!     divdir(3) = (rtp(1)*cos(rtp(2)) - rtpcp(1)*cos(rtpcp(2)))/dist

!     ! * calculate velocity perturbation *
!     !   outward radial component
!     velpet(1) = u0*expdist

!     !   vortical component
!     velpet(2) = -omega1*rtp(1)*0.5d0*expdist* &
!                 sin(rtpcp(2))*sin(rtp(3) - rtpcp(3))
!     velpet(3) = omega1*rtp(1)*0.5d0*expdist* &
!                 (sin(rtp(2))*cos(rtpcp(2)) - cos(rtp(2))*sin(rtpcp(2))*cos(rtp(3) - rtpcp(3)))

!     !   diverging component
!     veldivmag = u0div*dist/R_S*0.5d0*(1d0 - erf((dist - velrad)/(0.2d0*velrad)))
!     velpetDiv(1) = veldivmag*divdir(1)
!     velpetDiv(2) = veldivmag*divdir(2)
!     velpetDiv(3) = veldivmag*divdir(3)

!     !velpetDiv(:) = 0d0

!     veldamp = 0.5d0*(erf((RTP(1)-bb*ROUTLET)/(wb*ROUTLET)) - erf((RTP(1)-bt*ROUTLET)/(wt*ROUTLET)))

!     ! ** convert spherical velocity to cartesian velocity **
!     vxx(1) = vxxin(1) + veldamp * (velpetDiv(1) + &
!              (velpet(1)*sin(RTP(2))*cos(RTP(3)) + velpet(2)*cos(RTP(2))*cos(RTP(3)) - velpet(3)*sin(RTP(3))))
!     vxx(2) = vxxin(2) + veldamp * (velpetDiv(2) + &
!              (velpet(1)*sin(RTP(2))*sin(RTP(3)) + velpet(2)*cos(RTP(2))*sin(RTP(3)) + velpet(3)*cos(RTP(3))))
!     vxx(3) = vxxin(3) + veldamp * (velpetDiv(3) + &
!              (velpet(1)*cos(RTP(2)) - velpet(2)*sin(RTP(2))))

!     ! to convert cartesian to spherical velocity
!     ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
!     ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
!     ! vRTP(3) = vxx(2)*cos(RTP(3)) - vxx(1)*sin(RTP(3))

! END SUBROUTINE PERTURB_FLOW

subroutine load_background

    use setup3d
    IMPLICIT NONE

    integer :: ic, is, js, ks

    ! Solution Points
    !$acc  parallel loop collapse(4) present(preUsp,bgfUsp) async(1)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            preUsp(:, is, js, ks, ic) = bgfUsp(:, is, js, ks, ic)

        end do
        end do
        end do
    end do

    ! i-direction flux points
    !$acc  parallel loop collapse(4) present(preUifp,bgfUifp) async(2)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N + 1

            preUifp(:, is, js, ks, ic) = bgfUifp(:, is, js, ks, ic)

        end do
        end do
        end do
    end do

    ! j-direction flux points
    !$acc  parallel loop collapse(4) present(preUjfp,bgfUjfp) async(3)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N + 1
        do is = 1, N

            preUjfp(:, is, js, ks, ic) = bgfUjfp(:, is, js, ks, ic)

        end do
        end do
        end do
    end do

    ! k-direction flux points
    !$acc  parallel loop collapse(4) present(preUkfp,bgfUkfp) async(4)
    do ic = 1, NCELL
        do ks = 1, N + 1
        do js = 1, N
        do is = 1, N

            preUkfp(:, is, js, ks, ic) = bgfUkfp(:, is, js, ks, ic)

        end do
        end do
        end do
    end do
    !$acc wait

end subroutine load_background

subroutine calc_perturb(ipert)

    use setup3d
    IMPLICIT NONE

    integer, intent(in) :: ipert
    integer :: ic, is, js, ks, k
    double precision :: xx(3)
    double precision :: RTP(3), bxx(3), Bphi!, BphiL, BphiH

    !$acc routine (PERTURB_FLOW) seq

    ! BphiL = 4.0d4
    ! BphiH = 1.4d5
    ! Solution Points
    !$acc  parallel loop collapse(4) present(XXsolu,preUsp,Q) private(xx,bxx,RTP) async(1)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            xx(1) = XXsolu(1, is, js, ks, ic)
            xx(2) = XXsolu(2, is, js, ks, ic)
            xx(3) = XXsolu(3, is, js, ks, ic)

            !get Bfield at solution points
            bxx(1) = Q(1, is, js, ks, ic)
            bxx(2) = Q(2, is, js, ks, ic)
            bxx(3) = Q(3, is, js, ks, ic)

            ! *** convert xx to RTP ***
            ! calculate radius
            RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
            ! calculate theta
            RTP(2) = acos(xx(3)/RTP(1))
            ! calculate phi
            RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

            ! to convert Bfield in cartesian to spherical (only need abs(phi) for limiters)
            ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
            ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
            Bphi = abs(bxx(2)*cos(RTP(3)) - bxx(1)*sin(RTP(3)))

            if (Bphi .le. BphiH .and. Bphi .ge. BphiL) then
                call PERTURB_FLOW(xx, rtpci(ipert, 1:3), BMRperturbation(ipert, 1:3), &
                                  BMRperturbation(ipert, 4), preUsp(:, is, js, ks, ic), preUsp(:, is, js, ks, ic))
            end if

        end do
        end do
        end do
    end do

    ! i-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxi,preUifp,Qvfi) private(xx,bxx,RTP) async(2)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N + 1

            xx(1) = XXfluxi(1, is, js, ks, ic)
            xx(2) = XXfluxi(2, is, js, ks, ic)
            xx(3) = XXfluxi(3, is, js, ks, ic)

            !get Bfield at solution points
            bxx(1) = Qvfi(1, is, js, ks, ic)
            bxx(2) = Qvfi(2, is, js, ks, ic)
            bxx(3) = Qvfi(3, is, js, ks, ic)

            ! *** convert xx to RTP ***
            ! calculate radius
            RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
            ! calculate theta
            RTP(2) = acos(xx(3)/RTP(1))
            ! calculate phi
            RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

            ! to convert Bfield in cartesian to spherical (only need abs(phi) for limiters)
            ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
            ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
            Bphi = abs(bxx(2)*cos(RTP(3)) - bxx(1)*sin(RTP(3)))

            if (Bphi .le. BphiH .and. Bphi .ge. BphiL) then
                call PERTURB_FLOW(xx, rtpci(ipert, 1:3), BMRperturbation(ipert, 1:3), &
                                  BMRperturbation(ipert, 4), preUifp(:, is, js, ks, ic), preUifp(:, is, js, ks, ic))
            end if

        end do
        end do
        end do
    end do

    ! j-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxj,preUjfp,Qvfj) private(xx,bxx,RTP) async(3)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N + 1
        do is = 1, N

            xx(1) = XXfluxj(1, is, js, ks, ic)
            xx(2) = XXfluxj(2, is, js, ks, ic)
            xx(3) = XXfluxj(3, is, js, ks, ic)

            !get Bfield at solution points
            bxx(1) = Qvfj(1, is, js, ks, ic)
            bxx(2) = Qvfj(2, is, js, ks, ic)
            bxx(3) = Qvfj(3, is, js, ks, ic)

            ! *** convert xx to RTP ***
            ! calculate radius
            RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
            ! calculate theta
            RTP(2) = acos(xx(3)/RTP(1))
            ! calculate phi
            RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

            ! to convert Bfield in cartesian to spherical (only need abs(phi) for limiters)
            ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
            ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
            Bphi = abs(bxx(2)*cos(RTP(3)) - bxx(1)*sin(RTP(3)))

            if (Bphi .le. BphiH .and. Bphi .ge. BphiL) then
                call PERTURB_FLOW(xx, rtpci(ipert, 1:3), BMRperturbation(ipert, 1:3), &
                                  BMRperturbation(ipert, 4), preUjfp(:, is, js, ks, ic), preUjfp(:, is, js, ks, ic))
            end if

        end do
        end do
        end do
    end do

    ! k-direction flux points
    !$acc  parallel loop collapse(4) present(XXfluxk,preUkfp,Qvfk) private(xx,bxx,RTP) async(4)
    do ic = 1, NCELL
        do ks = 1, N + 1
        do js = 1, N
        do is = 1, N

            xx(1) = XXfluxk(1, is, js, ks, ic)
            xx(2) = XXfluxk(2, is, js, ks, ic)
            xx(3) = XXfluxk(3, is, js, ks, ic)

            !get Bfield at solution points
            bxx(1) = Qvfk(1, is, js, ks, ic)
            bxx(2) = Qvfk(2, is, js, ks, ic)
            bxx(3) = Qvfk(3, is, js, ks, ic)

            ! *** convert xx to RTP ***
            ! calculate radius
            RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
            ! calculate theta
            RTP(2) = acos(xx(3)/RTP(1))
            ! calculate phi
            RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

            ! to convert Bfield in cartesian to spherical (only need abs(phi) for limiters)
            ! vRTP(1) = vxx(1)*sin(RTP(2))*cos(RTP(3)) + vxx(2)*sin(RTP(2))*sin(RTP(3)) + vxx(3)*cos(RTP(2))
            ! vRTP(2) = vxx(1)*cos(RTP(2))*cos(RTP(3)) + vxx(2)*cos(RTP(2))*sin(RTP(3)) - vxx(3)*sin(RTP(2))
            Bphi = abs(bxx(2)*cos(RTP(3)) - bxx(1)*sin(RTP(3)))

            if (Bphi .le. BphiH .and. Bphi .ge. BphiL) then
                call PERTURB_FLOW(xx, rtpci(ipert, 1:3), BMRperturbation(ipert, 1:3), &
                                  BMRperturbation(ipert, 4), preUkfp(:, is, js, ks, ic), preUkfp(:, is, js, ks, ic))
            end if

        end do
        end do
        end do
    end do
    !$acc wait

    ! call get_umax

end subroutine calc_perturb

subroutine backgroundAndPerturb

    use setup3d
    IMPLICIT NONE

    integer :: ic, is, js, ks, ipert
    double precision :: xx(3)

    !$acc routine (PERTURB_FLOW) seq

    ! Solution Points
    !$acc  parallel loop collapse(4) present(XXsolu,preUsp,bgfUsp) private(xx) async(1)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            xx(1) = XXsolu(1, is, js, ks, ic)
            xx(2) = XXsolu(2, is, js, ks, ic)
            xx(3) = XXsolu(3, is, js, ks, ic)

            preUsp(:, is, js, ks, ic) = bgfUsp(:, is, js, ks, ic)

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
    !$acc  parallel loop collapse(4) present(XXfluxi,preUifp,bgfUifp) private(xx) async(2)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N + 1

            xx(1) = XXfluxi(1, is, js, ks, ic)
            xx(2) = XXfluxi(2, is, js, ks, ic)
            xx(3) = XXfluxi(3, is, js, ks, ic)

            preUifp(:, is, js, ks, ic) = bgfUifp(:, is, js, ks, ic)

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
    !$acc  parallel loop collapse(4) present(XXfluxj,preUjfp,bgfUjfp) private(xx) async(3)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N + 1
        do is = 1, N

            xx(1) = XXfluxj(1, is, js, ks, ic)
            xx(2) = XXfluxj(2, is, js, ks, ic)
            xx(3) = XXfluxj(3, is, js, ks, ic)

            preUjfp(:, is, js, ks, ic) = bgfUjfp(:, is, js, ks, ic)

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
    !$acc  parallel loop collapse(4) present(XXfluxk,preUkfp,bgfUkfp) private(xx) async(4)
    do ic = 1, NCELL
        do ks = 1, N + 1
        do js = 1, N
        do is = 1, N

            xx(1) = XXfluxk(1, is, js, ks, ic)
            xx(2) = XXfluxk(2, is, js, ks, ic)
            xx(3) = XXfluxk(3, is, js, ks, ic)

            preUkfp(:, is, js, ks, ic) = bgfUkfp(:, is, js, ks, ic)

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

end subroutine backgroundAndPerturb
