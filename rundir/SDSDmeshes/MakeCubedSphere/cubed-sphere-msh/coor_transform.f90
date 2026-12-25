    subroutine sphere2xyz(theta,phi,radius,xx)
    use setup,only : pi
    implicit none
    double precision,intent(inout) :: theta,phi,radius
    double precision,intent(out) :: xx(3)
    double precision :: tol

    ! ====================================================================
    ! theta: angle with x-coordinate
    ! phi: angle with z-coordinate
    ! ====================================================================

    tol = 1d-5
    if (phi.GT.pi.OR.phi.LT.0.d0) then
        if ( abs(phi-pi).GT.tol.and.abs(phi).GT.tol ) then
            print *,'input of coordinate transformation is wrong'
        else
            if (phi.GT.pi)   phi = pi
            if (phi.LT.0.d0) phi = 0.d0
        end if
    end if

    if (theta.LT.0.d0.OR.theta.GT.2*pi) then
        if (abs(theta).GT.tol.and.abs(theta-2*pi).GT.tol) then
            print *,'input of coordinate transformation is wrong'
        else
            if (theta.LT.0.d0) theta = 0.d0
            if (theta.GT.2*pi) theta = 2*pi
        end if
    end if

    if (radius.LT.0.d0) print *,'input of coordinate transformation is wrong'

    xx = 0.d0
    
    xx(1) = radius*dsin(phi)*dcos(theta)
    xx(2) = radius*dsin(phi)*dsin(theta)
    xx(3) = radius*dcos(phi)

    end subroutine sphere2xyz


    subroutine xyz2sphere(xx,theta,phi,radius)
    use setup,only : pi
    implicit none

    double precision,intent(in) :: xx(3)
    double precision,intent(out) :: theta,phi,radius

    radius = norm2(xx)

    if (xx(2).GE.0.d0) then
        theta = acos(xx(1)/dsqrt(xx(1)**2+xx(2)**2))
    else
        theta = -acos(xx(1)/dsqrt(xx(1)**2+xx(2)**2))+pi*2
    end if

    phi = acos(xx(3)/radius)

    end subroutine xyz2sphere
