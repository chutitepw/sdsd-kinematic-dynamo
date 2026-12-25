    subroutine create_init_hex
    use setup
    implicit none

    integer :: iv,i_theta,icell,k
    double precision :: theta,phi,rx(3)
    double precision :: arc

    ! =======================================================================
    ! =================expanded view of cube=================================

    !                   7----------6
    !                   |          |
    !                   |  face 5  | 
    !                   |          |
    !        7----------8----------5----------6----------7
    !        |          |          |          |          |
    !        |  face 4  |  face 1  |  face 2  |  face 3  | 
    !        |          |          |          |          |
    !        3----------4----------1----------2----------3
    !                   |          |
    !                   |  face 6  |
    !                   |          |
    !                   3----------2
    ! =======================================================================

    ! computes coordinates of initial 16 corner points
    ! first 8 belongs to the bottom sphere surface
    ! the other belongs to the top sphere surface
    NVERT = 16
    allocate(XV(NVERT),YV(NVERT),ZV(NVERT))

    arc = dsqrt(2.d0)/2
    arc = datan(arc)

    do iv = 1,8
        if (iv.LE.4) then
            phi = arc + pi/2
            i_theta = iv
        else
            phi = -arc+ pi/2
            i_theta = iv - 4
        end if
        theta = pi/4 + pi/2*(i_theta-1)
        call sphere2xyz(theta,phi,RINLET,rx)
        XV(iv) = rx(1)
        YV(iv) = rx(2)
        ZV(iv) = rx(3)
    end do

    do iv = 9,16
        if (iv.LE.12) then
            phi = arc + pi/2
            i_theta = iv - 8
        else
            phi = -arc+ pi/2
            i_theta = iv - 12
        end if
        theta = pi/4 + pi/2*(i_theta-1)
        call sphere2xyz(theta,phi,ROUTLET,rx)
        XV(iv) = rx(1)
        YV(iv) = rx(2)
        ZV(iv) = rx(3)
    end do

    ! give connectivity
    NCELL = 6
    allocate(IVCELL(NCELL,8))

    ! cell 1: front cell
    IVCELL(1,1) = 1
    IVCELL(1,2) = 5
    IVCELL(1,3) = 8
    IVCELL(1,4) = 4

    ! cell 2: east cell
    IVCELL(2,1) = 2
    IVCELL(2,2) = 6
    IVCELL(2,3) = 5
    IVCELL(2,4) = 1

    ! cell 3: back cell
    IVCELL(3,1) = 3
    IVCELL(3,2) = 7
    IVCELL(3,3) = 6
    IVCELL(3,4) = 2
    
    ! cell 4: west cell
    IVCELL(4,1) = 4
    IVCELL(4,2) = 8
    IVCELL(4,3) = 7
    IVCELL(4,4) = 3

    ! cell 5: north cell
    IVCELL(5,1) = 5
    IVCELL(5,2) = 6
    IVCELL(5,3) = 7
    IVCELL(5,4) = 8

    ! cell 6: south cell
    IVCELL(6,1) = 2
    IVCELL(6,2) = 1
    IVCELL(6,3) = 4
    IVCELL(6,4) = 3

    do icell = 1,6
        do k = 5,8
            IVCELL(icell,k) = IVCELL(icell,k-4) + 8
        end do
    end do



    end subroutine create_init_hex