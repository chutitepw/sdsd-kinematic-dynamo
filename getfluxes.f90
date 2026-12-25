SUBROUTINE getrusanovflux(preUl, preUr, Qfl, Qfr, Fnl, Fnr, normf, sign_l, sign_r, eigv)

    use setup3d
    IMPLICIT NONE
    !$acc routine seq

    integer, intent(in) :: sign_l, sign_r
    double precision, intent(in) :: preUl(3), preUr(3), Qfl(numv), Qfr(numv), normf(3)
    double precision, intent(out):: Fnl(numv), Fnr(numv), eigv
    double precision :: ul, vl, wl, ur, vr, wr, Vn_l, Vn_r, &
        Bxl, Byl, Bzl, Bxr, Byr, Bzr, Bx, By, Bz, psil, psir, Bn_l, Bn_r, c_h
    double precision :: magnorm, unit_x, unit_y, unit_z

!   get the magnitude of normal vector |J| div(\xi) or |J| div(\eta) from left cell
    magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

!   unit normal vector pointing from left cell to right cell
    unit_x = normf(1)/magnorm*sign_l
    unit_y = normf(2)/magnorm*sign_l
    unit_z = normf(3)/magnorm*sign_l

!   compute the Rusanov flux on physical domain along vector (unit_x,unit_y,unit_z)
    !for the left side
    ul = preUl(1)
    vl = preUl(2)
    wl = preUl(3)
    Bxl = Qfl(1)
    Byl = Qfl(2)
    Bzl = Qfl(3)
    psil = Qfl(4)

    Vn_l = ul*unit_x + vl*unit_y + wl*unit_z
    Bn_l = Bxl*unit_x + Byl*unit_y + Bzl*unit_z

    !for the right side
    ur = preUr(1)
    vr = preUr(2)
    wr = preUr(3)
    Bxr = Qfr(1)
    Byr = Qfr(2)
    Bzr = Qfr(3)
    psir = Qfr(4)

    Vn_r = ur*unit_x + vr*unit_y + wr*unit_z
    Bn_r = Bxr*unit_x + Byr*unit_y + Bzr*unit_z

    ! c_h = wspd + wspd*0.5d0*(sqrt(ul**2 + vl**2 + wl**2)+sqrt(ur**2 + vr**2 + wr**2)) - 0.5d0*(sqrt(ul**2 + vl**2 + wl**2)+sqrt(ur**2 + vr**2 + wr**2))
    c_h = wspd*umax_g
    ! c_h = wspd + 0.5d0*(sqrt(ul**2 + vl**2 + wl**2)+sqrt(ur**2 + vr**2 + wr**2))

!   calculate the normal flux component at left side
    Fnl(1) = (vl*Bxl - ul*Byl)*unit_y + (wl*Bxl - ul*Bzl)*unit_z
    Fnl(2) = (ul*Byl - vl*Bxl)*unit_x + (wl*Byl - vl*Bzl)*unit_z
    Fnl(3) = (ul*Bzl - wl*Bxl)*unit_x + (vl*Bzl - wl*Byl)*unit_y

!   calculate the normal flux component at right side
    Fnr(1) = (vr*Bxr - ur*Byr)*unit_y + (wr*Bxr - ur*Bzr)*unit_z
    Fnr(2) = (ur*Byr - vr*Bxr)*unit_x + (wr*Byr - vr*Bzr)*unit_z
    Fnr(3) = (ur*Bzr - wr*Bxr)*unit_x + (vr*Bzr - wr*Byr)*unit_y

!!!! divergence cleaning

    Fnl(1) = Fnl(1) + c_h*psil*unit_x
    Fnr(1) = Fnr(1) + c_h*psir*unit_x

    Fnl(2) = Fnl(2) + c_h*psil*unit_y
    Fnr(2) = Fnr(2) + c_h*psir*unit_y

    Fnl(3) = Fnl(3) + c_h*psil*unit_z
    Fnr(3) = Fnr(3) + c_h*psir*unit_z

    Fnl(4) = c_h*Bn_l
    Fnr(4) = c_h*Bn_r

    eigv = 0.5d0*dabs(Vn_l + Vn_r)! + c_h

!   Rusanov flux for left cell on physical domain
    Fnl = 0.5d0*(Fnl + Fnr - eigv*(Qfr - Qfl))

!   Transfer to computational domain for left cell
    Fnl(1:numv) = magnorm*sign_l*Fnl(1:numv)

!  Transfer to computational domain for right cell
    Fnr(1:numv) = sign_l*sign_r*Fnl(1:numv)

END SUBROUTINE getrusanovflux

SUBROUTINE getIfluxvectors(preU, Qi, Fi, Gi, Hi)

    use setup3d, only: numv, wspd, umax_g
    IMPLICIT NONE

    !$acc routine seq

    double precision, intent(in) ::  Qi(numv), preU(3)
    double precision, intent(out)::  Fi(numv), Gi(numv), Hi(numv)
    double precision :: Bx, By, Bz, psi
    double precision :: u, v, w, c_h

    Bx = Qi(1)
    By = Qi(2)
    Bz = Qi(3)

    u = preU(1)
    v = preU(2)
    w = preU(3)

    psi = Qi(4)

    ! c_h = wspd + wspd*sqrt(u**2 + v**2 + w**2) - sqrt(u**2 + v**2 + w**2)
    c_h = wspd*umax_g
    ! c_h = wspd + sqrt(u**2 + v**2 + w**2)

    !compute flux vector F
    Fi(1) = 0.d0
    Fi(2) = u*By - v*Bx
    Fi(3) = u*Bz - w*Bx

    !compute flux vector G
    Gi(1) = v*Bx - u*By
    Gi(2) = 0.d0
    Gi(3) = v*Bz - w*By

    !compute flux vector H
    Hi(1) = w*Bx - Bz*u
    Hi(2) = w*By - Bz*v
    Hi(3) = 0.d0

    ! divergence cleaning
    Fi(1) = Fi(1) + c_h*psi
    Gi(2) = Gi(2) + c_h*psi
    Hi(3) = Hi(3) + c_h*psi

    Fi(4) = c_h*Bx
    Gi(4) = c_h*By
    Hi(4) = c_h*Bz

END SUBROUTINE getIfluxvectors

SUBROUTINE getVfluxvectors(nablaQ, Fv, Gv, Hv, etause)

    use setup3d

    IMPLICIT NONE
    !$acc routine seq

    double precision, intent(in) :: nablaQ(numv, 3), etause
    double precision, intent(out) :: Fv(numv), Gv(numv), Hv(numv)
    double precision :: Jx, Jy, Jz
    double precision :: Bxy, Byx, Bzy, Byz, Bzx, Bxz
    double precision, dimension(3) :: dBx, dBy, dBz, dpsi

    dBx(:) = nablaQ(1, :)
    dBy(:) = nablaQ(2, :)
    dBz(:) = nablaQ(3, :)
    dpsi(:) = nablaQ(4, :)

    Bxy = dBx(2)
    Bxz = dBx(3)
    Byx = dBy(1)
    Byz = dBy(3)
    Bzx = dBz(1)
    Bzy = dBz(2)

    ! Resistive term from magnetic
    Jx = Bzy - Byz
    Jy = Bxz - Bzx
    Jz = Byx - Bxy

    Fv(1) = 0.0d0
    Fv(2) = etause*Jz
    Fv(3) = -etause*Jy

    Gv(1) = -etause*Jz
    Gv(2) = 0.0d0
    Gv(3) = etause*Jx

    Hv(1) = etause*Jy
    Hv(2) = -etause*Jx
    Hv(3) = 0.d0

    Fv(4) = 0.d0
    Gv(4) = 0.d0
    Hv(4) = 0.d0
    
END SUBROUTINE getVfluxvectors

SUBROUTINE getVfluxvectors_pc(nablaQ, Fv, Gv, Hv, nx, ny, nz, etause)

    use setup3d

    IMPLICIT NONE
    !$acc routine seq

    double precision, intent(in) :: nablaQ(numv, 3), etause, nx, ny, nz
    double precision, intent(out) :: Fv(numv), Gv(numv), Hv(numv)
    double precision :: Jx, Jy, Jz
    double precision :: Bxx, Bxy, Bxz, Byx, Byy, Byz, Bzx, Bzy, Bzz, Bder1(3,3), Bder2(3,3)
    double precision, dimension(3) :: dBx, dBy, dBz, dpsi

    !$acc routine (visMagBC_pc) seq

    dBx(:) = nablaQ(1, :)
    dBy(:) = nablaQ(2, :)
    dBz(:) = nablaQ(3, :)
    dpsi(:) = nablaQ(4, :)

    Bxx = dBx(1)
    Bxy = dBx(2)
    Bxz = dBx(3)
    Byx = dBy(1)
    Byy = dBy(2)
    Byz = dBy(3)
    Bzx = dBz(1)
    Bzy = dBz(2)
    Bzz = dBz(3)

    Bder1(1,1) = Bxx
    Bder1(1,2) = Bxy
    Bder1(1,3) = Bxz
    Bder1(2,1) = Byx
    Bder1(2,2) = Byy
    Bder1(2,3) = Byz
    Bder1(3,1) = Bzx
    Bder1(3,2) = Bzy
    Bder1(3,3) = Bzz

    call visMagBC_pc(nx,ny,nz,Bder1,Bder2)

    Bxx = Bder2(1,1)
    Bxy = Bder2(1,2)
    Bxz = Bder2(1,3)
    Byx = Bder2(2,1)
    Byy = Bder2(2,2)
    Byz = Bder2(2,3)
    Bzx = Bder2(3,1)
    Bzy = Bder2(3,2)
    Bzz = Bder2(3,3)

    ! Resistive term from magnetic
    Jx = Bzy - Byz
    Jy = Bxz - Bzx
    Jz = Byx - Bxy

    Fv(1) = 0.0d0
    Fv(2) = etause*Jz
    Fv(3) = -etause*Jy

    Gv(1) = -etause*Jz
    Gv(2) = 0.0d0
    Gv(3) = etause*Jx

    Hv(1) = etause*Jy
    Hv(2) = -etause*Jx
    Hv(3) = 0.d0

    Fv(4) = 0.d0
    Gv(4) = 0.d0
    Hv(4) = 0.d0

END SUBROUTINE getVfluxvectors_pc

SUBROUTINE getVfluxvectors_pr(nablaQ, Fv, Gv, Hv, nx, ny, nz, etause)

    use setup3d

    IMPLICIT NONE
    !$acc routine seq

    double precision, intent(in) :: nablaQ(numv, 3), etause, nx, ny, nz
    double precision, intent(out) :: Fv(numv), Gv(numv), Hv(numv)
    double precision :: Jx, Jy, Jz
    double precision :: Bxx, Bxy, Bxz, Byx, Byy, Byz, Bzx, Bzy, Bzz, Bder1(3,3), Bder2(3,3)
    double precision, dimension(3) :: dBx, dBy, dBz, dpsi

    !$acc routine (visMagBC_pr) seq

    dBx(:) = nablaQ(1, :)
    dBy(:) = nablaQ(2, :)
    dBz(:) = nablaQ(3, :)
    dpsi(:) = nablaQ(4, :)

    Bxx = dBx(1)
    Bxy = dBx(2)
    Bxz = dBx(3)
    Byx = dBy(1)
    Byy = dBy(2)
    Byz = dBy(3)
    Bzx = dBz(1)
    Bzy = dBz(2)
    Bzz = dBz(3)

    Bder1(1,1) = Bxx
    Bder1(1,2) = Bxy
    Bder1(1,3) = Bxz
    Bder1(2,1) = Byx
    Bder1(2,2) = Byy
    Bder1(2,3) = Byz
    Bder1(3,1) = Bzx
    Bder1(3,2) = Bzy
    Bder1(3,3) = Bzz

    call visMagBC_pr(nx,ny,nz,Bder1,Bder2)

    Bxx = Bder2(1,1)
    Bxy = Bder2(1,2)
    Bxz = Bder2(1,3)
    Byx = Bder2(2,1)
    Byy = Bder2(2,2)
    Byz = Bder2(2,3)
    Bzx = Bder2(3,1)
    Bzy = Bder2(3,2)
    Bzz = Bder2(3,3)

    ! Resistive term from magnetic
    Jx = Bzy - Byz
    Jy = Bxz - Bzx
    Jz = Byx - Bxy

    Fv(1) = 0.0d0
    Fv(2) = etause*Jz
    Fv(3) = -etause*Jy

    Gv(1) = -etause*Jz
    Gv(2) = 0.0d0
    Gv(3) = etause*Jx

    Hv(1) = etause*Jy
    Hv(2) = -etause*Jx
    Hv(3) = 0.d0

    Fv(4) = 0.d0
    Gv(4) = 0.d0
    Hv(4) = 0.d0

END SUBROUTINE getVfluxvectors_pr

SUBROUTINE visMagBC_pc(nx, ny, nz, Bder1, Bder2)

    implicit none
    !$acc routine seq
    double precision, dimension(:,:), intent(in) :: Bder1(3,3)
    double precision, dimension(:,:), intent(out) :: Bder2(3,3)
    double precision, dimension(:,:) :: A(3,3), AT(3,3)
    double precision, dimension(:,:) :: temp1(3,3), temp2(3,3)

    double precision, intent(in) :: nx, ny, nz
    double precision :: theta, phi
    integer :: i, j, k

    temp1(:,:) = 0d0
    temp2(:,:) = 0d0
    Bder2(:,:) = 0d0

    phi = atan2(ny, nx)
    theta = acos(nz)

    A(1, 1) = dsin(theta)*dcos(phi)
    A(1, 2) = dsin(theta)*dsin(phi)
    A(1, 3) = dcos(theta)
    A(2, 1) = dcos(theta)*dcos(phi)
    A(2, 2) = dcos(theta)*dsin(phi)
    A(2, 3) = -dsin(theta)
    A(3, 1) = -dsin(phi)
    A(3, 2) = dcos(phi)
    A(3, 3) = 0.d0

    AT(1, 1) = dsin(theta)*dcos(phi)
    AT(1, 2) = dcos(theta)*dcos(phi)
    AT(1, 3) = -dsin(phi)
    AT(2, 1) = dsin(theta)*dsin(phi)
    AT(2, 2) = dcos(theta)*dsin(phi)
    AT(2, 3) = dcos(phi)
    AT(3, 1) = dcos(theta)
    AT(3, 2) = -dsin(theta)
    AT(3, 3) = 0.d0

    do i = 1,3
        do j = 1,3
            do k = 1,3
                temp1(i,j) = temp1(i,j) + A(i,k)*Bder1(k,j)
            end do
        end do
    end do

    do i = 1,3
        do j = 1,3
            do k = 1,3
                temp2(i,j) = temp2(i,j) + temp1(i,k)*AT(k,j)
            end do
        end do
    end do

    ! temp2 is now in spherical coordinates

    ! apply boundary conditions
    ! Br = 0, dBrdtheta = 0, dBrdphi = 0, d(rBtheta)dr = 0, d(rBphi)dr = 0
    temp2(1,2) = 0d0
    temp2(1,3) = 0d0
    temp2(2,1) = 0d0
    temp2(3,1) = 0d0

    ! change back to cartesian coordinates
    temp1(:,:) = 0d0

    do i = 1,3
        do j = 1,3
            do k = 1,3
                temp1(i,j) = temp1(i,j) + AT(i,k)*temp2(k,j)
            end do
        end do
    end do

    do i = 1,3
        do j = 1,3
            do k = 1,3
                Bder2(i,j) = Bder2(i,j) + temp1(i,k)*A(k,j)
            end do
        end do
    end do

end subroutine visMagBC_pc

SUBROUTINE visMagBC_pr(nx, ny, nz, Bder1, Bder2)

    implicit none
    !$acc routine seq
    double precision, dimension(:,:), intent(in) :: Bder1(3,3)
    double precision, dimension(:,:), intent(out) :: Bder2(3,3)
    double precision, dimension(:,:) :: A(3,3), AT(3,3)
    double precision, dimension(:,:) :: temp1(3,3), temp2(3,3)

    double precision, intent(in) :: nx, ny, nz
    double precision :: theta, phi
    integer :: i, j, k

    temp1(:,:) = 0d0
    temp2(:,:) = 0d0
    Bder2(:,:) = 0d0

    phi = atan2(ny, nx)
    theta = acos(nz)

    A(1, 1) = dsin(theta)*dcos(phi)
    A(1, 2) = dsin(theta)*dsin(phi)
    A(1, 3) = dcos(theta)
    A(2, 1) = dcos(theta)*dcos(phi)
    A(2, 2) = dcos(theta)*dsin(phi)
    A(2, 3) = -dsin(theta)
    A(3, 1) = -dsin(phi)
    A(3, 2) = dcos(phi)
    A(3, 3) = 0.d0

    AT(1, 1) = dsin(theta)*dcos(phi)
    AT(1, 2) = dcos(theta)*dcos(phi)
    AT(1, 3) = -dsin(phi)
    AT(2, 1) = dsin(theta)*dsin(phi)
    AT(2, 2) = dcos(theta)*dsin(phi)
    AT(2, 3) = dcos(phi)
    AT(3, 1) = dcos(theta)
    AT(3, 2) = -dsin(theta)
    AT(3, 3) = 0.d0

    do i = 1,3
        do j = 1,3
            do k = 1,3
                temp1(i,j) = temp1(i,j) + A(i,k)*Bder1(k,j)
            end do
        end do
    end do

    do i = 1,3
        do j = 1,3
            do k = 1,3
                temp2(i,j) = temp2(i,j) + temp1(i,k)*AT(k,j)
            end do
        end do
    end do

    ! temp2 is now in spherical coordinates

    ! apply boundary conditions
    ! dBrdr = 0, dBthetadtheta = 0, dBthetadphi = 0, dBphidtheta = 0, dBphidphi = 0
    temp2(1,1) = 0d0
    temp2(2,2) = 0d0
    temp2(2,3) = 0d0
    temp2(3,2) = 0d0
    temp2(3,3) = 0d0

    ! change back to cartesian coordinates
    temp1(:,:) = 0d0

    do i = 1,3
        do j = 1,3
            do k = 1,3
                temp1(i,j) = temp1(i,j) + AT(i,k)*temp2(k,j)
            end do
        end do
    end do

    do i = 1,3
        do j = 1,3
            do k = 1,3
                Bder2(i,j) = Bder2(i,j) + temp1(i,k)*A(k,j)
            end do
        end do
    end do

end subroutine visMagBC_pr


