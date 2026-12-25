subroutine refine
    use setup
    implicit none

    integer :: icell, k, iv, Ndim(3), IC2V(8), Nnode_c, Ncell_c, Np, j, &
               enode, ii, jj, kk, iface, Np1, Np2, mm, nn, checkmatch, Npp(2), &
               exmm, exnn, existnode, iedge, gnid
    integer, allocatable :: celltype(:), gnode_factor(:)
    double precision :: xsi(8), bet(8), xxs(3, 8), radius(8), tol, rx(3), tolplot
    double precision :: xi, eta, beta
    integer, allocatable :: isfacenod(:), isedgenod(:)

    TYPE cellinfo
        INTEGER, ALLOCATABLE, DIMENSION(:, :, :) :: gnumnode
        INTEGER :: Nxi, Neta, Nbeta
    END TYPE

    TYPE(cellinfo), DIMENSION(NCELL) :: cinfo

    TYPE edgeinfo
        INTEGER, ALLOCATABLE, DIMENSION(:) :: gedgenode
    END TYPE

    TYPE(edgeinfo), DIMENSION(NEDGE) :: edinfo

    TYPE faceinfo
        INTEGER, ALLOCATABLE, DIMENSION(:) :: gfacenode(:, :)
    END TYPE

    TYPE(faceinfo), DIMENSION(NFACE) :: finfo

    tol = 1d-5
    tolplot = 1d-5
    plotnodes = 0
    plotcells = 0
    Nnode_c = (6*(Nzonal - 1)**2 + 12*(Nzonal - 1) + 8)*(Nradius + 1)
    Ncell_c = 6*Nradius*Nzonal**2
    allocate (plotX(3, Nnode_c))
    allocate (connec_c2n(8, Ncell_c), gnode_factor(Nnode_c))

    gnode_factor = 0

    allocate (isfacenod(NFACE), isedgenod(NEDGE))
    isfacenod = 0
    isedgenod = 0

    allocate (celltype(NCELL))
    do icell = 1, NCELL
        do k = 1, 8
            iv = IVCELL(icell, k)
            xxs(1, k) = XV(iv)
            xxs(2, k) = YV(iv)
            xxs(3, k) = ZV(iv)
        end do
        do k = 1, 8
            radius(k) = norm2(xxs(:, k))
        end do
        if ((abs(radius(1) - radius(2)) .LT. tol) .and. (abs(radius(1) - radius(3)) .LT. tol) &
            .and. (abs(radius(1) - radius(4)) .LT. tol)) then
            if ((abs(radius(5) - radius(6)) .LT. tol) .and. (abs(radius(5) - radius(7)) .LT. tol) &
                .and. (abs(radius(5) - radius(8)) .LT. tol)) then
                celltype(icell) = 3
            end if
        else if ((abs(radius(1) - radius(2)) .LT. tol) .and. (abs(radius(1) - radius(5)) .LT. tol) &
                 .and. (abs(radius(1) - radius(6)) .LT. tol)) then
            if ((abs(radius(3) - radius(4)) .LT. tol) .and. (abs(radius(3) - radius(7)) .LT. tol) &
                .and. (abs(radius(3) - radius(8)) .LT. tol)) then
                celltype(icell) = 2
            end if
        else if ((abs(radius(2) - radius(3)) .LT. tol) .and. (abs(radius(2) - radius(6)) .LT. tol) &
                 .and. (abs(radius(2) - radius(7)) .LT. tol)) then
            if ((abs(radius(1) - radius(4)) .LT. tol) .and. (abs(radius(1) - radius(5)) .LT. tol) &
                .and. (abs(radius(1) - radius(8)) .LT. tol)) then
                celltype(icell) = 1
            end if
        else
            print *, 'error'
        end if
    end do

    do icell = 1, NCELL
        cinfo(icell)%Nxi = Nzonal
        cinfo(icell)%Neta = Nzonal
        cinfo(icell)%Nbeta = Nzonal
        if (celltype(icell) .eq. 1) then
            cinfo(icell)%Nxi = Nradius
        else if (celltype(icell) .eq. 2) then
            cinfo(icell)%Neta = Nradius
        else
            cinfo(icell)%Nbeta = Nradius
        end if
        Ndim(1) = cinfo(icell)%Nxi
        Ndim(2) = cinfo(icell)%Neta
        Ndim(3) = cinfo(icell)%Nbeta
        allocate (cinfo(icell)%gnumnode(Ndim(1) + 1, Ndim(2) + 1, Ndim(3) + 1))
    end do

    do icell = 1, NCELL

        do k = 1, 8
            IC2V(k) = IVCELL(icell, k)
        end do

        Ndim(1) = cinfo(icell)%Nxi
        Ndim(2) = cinfo(icell)%Neta
        Ndim(3) = cinfo(icell)%Nbeta

        cinfo(icell)%gnumnode(1, 1, 1) = IC2V(1)
        cinfo(icell)%gnumnode(Ndim(1) + 1, 1, 1) = IC2V(2)
        cinfo(icell)%gnumnode(Ndim(1) + 1, Ndim(2) + 1, 1) = IC2V(3)
        cinfo(icell)%gnumnode(1, Ndim(2) + 1, 1) = IC2V(4)
        cinfo(icell)%gnumnode(1, 1, Ndim(3) + 1) = IC2V(5)
        cinfo(icell)%gnumnode(Ndim(1) + 1, 1, Ndim(3) + 1) = IC2V(6)
        cinfo(icell)%gnumnode(Ndim(1) + 1, Ndim(2) + 1, Ndim(3) + 1) = IC2V(7)
        cinfo(icell)%gnumnode(1, Ndim(2) + 1, Ndim(3) + 1) = IC2V(8)

        do k = 1, 8
            gnid = IC2V(k)
            if (gnode_factor(gnid) == 0) then
                plotnodes = plotnodes + 1
                plotX(1, gnid) = XV(gnid)
                plotX(2, gnid) = YV(gnid)
                plotX(3, gnid) = ZV(gnid)
            end if
            gnode_factor(gnid) = gnode_factor(gnid) + 1
        end do
    end do

    if (plotnodes /= NVERT) then
        write (*, *) 'something wrong in refinement, my friend'
    end if

    do icell = 1, NCELL

        Ndim(1) = cinfo(icell)%Nxi
        Ndim(2) = cinfo(icell)%Neta
        Ndim(3) = cinfo(icell)%Nbeta

        do j = 1, 8
            xxs(1, j) = XV(IVCELL(icell, j))
            xxs(2, j) = YV(IVCELL(icell, j))
            xxs(3, j) = ZV(IVCELL(icell, j))
        end do

        do k = 1, 12
            iedge = IC2E(icell, k)
            select case (k)
            case (1)
                Np = Ndim(1)
            case (2)
                Np = Ndim(2)
            case (3)
                Np = Ndim(1)
            case (4)
                Np = Ndim(2)
            case (5)
                Np = Ndim(1)
            case (6)
                Np = Ndim(2)
            case (7)
                Np = Ndim(1)
            case (8)
                Np = Ndim(2)
            case (9)
                Np = Ndim(3)
            case (10)
                Np = Ndim(3)
            case (11)
                Np = Ndim(3)
            case (12)
                Np = Ndim(3)
            end select

            do enode = 1, Np - 1
                select case (k)
                case (1)
                    ii = enode + 1
                    jj = 1
                    kk = 1
                case (2)
                    ii = Ndim(1) + 1
                    jj = enode + 1
                    kk = 1
                case (3)
                    ii = enode + 1
                    jj = Ndim(2) + 1
                    kk = 1
                case (4)
                    ii = 1
                    jj = enode + 1
                    kk = 1
                case (5)
                    ii = enode + 1
                    jj = 1
                    kk = Ndim(3) + 1
                case (6)
                    ii = Ndim(1) + 1
                    jj = enode + 1
                    kk = Ndim(3) + 1
                case (7)
                    ii = enode + 1
                    jj = Ndim(2) + 1
                    kk = Ndim(3) + 1
                case (8)
                    ii = 1
                    jj = enode + 1
                    kk = Ndim(3) + 1
                case (9)
                    ii = 1
                    jj = 1
                    kk = enode + 1
                case (10)
                    ii = Ndim(1) + 1
                    jj = 1
                    kk = enode + 1
                case (11)
                    ii = Ndim(1) + 1
                    jj = Ndim(2) + 1
                    kk = enode + 1
                case (12)
                    ii = 1
                    jj = Ndim(2) + 1
                    kk = enode + 1
                end select

                xi = dble(ii - 1)/dble(Ndim(1))
                eta = dble(jj - 1)/dble(Ndim(2))
                beta = dble(kk - 1)/dble(Ndim(3))

                call Coor_transfinite(xxs, xi, eta, beta, rx)

                ! print *,'iedge=',iedge

                if (isedgenod(iedge) == 1) then
                    checkmatch = 0
                    do existnode = 1, Np - 1
                        gnid = edinfo(iedge)%gedgenode(existnode)
                        if (distcalc(rx, gnid) <= tolplot) then
                            ! the nodes are identical
                            cinfo(icell)%gnumnode(ii, jj, kk) = gnid
                            gnode_factor(gnid) = gnode_factor(gnid) + 1
                            checkmatch = 1
                        end if
                    end do
                    if (checkmatch == 0) then
                        write (*, *) " Something wrong tecplotter3dsetup 2, edge"
                        do existnode = 1, Np - 1
                            gnid = edinfo(iedge)%gedgenode(existnode)
                            print *, plotX(1:3, gnid)
                        end do
                        stop
                    end if
                else
                    if (enode .eq. 1) then
                        allocate (edinfo(iedge)%gedgenode(Np))
                    end if
                    ! if (iedge.eq.13.and.enode.eq.1) print *,'--------'
                    ! if (iedge.eq.13) then
                    !     print *,'rx=',rx
                    ! end if
                    plotnodes = plotnodes + 1
                    plotX(1, plotnodes) = rx(1)
                    plotX(2, plotnodes) = rx(2)
                    plotX(3, plotnodes) = rx(3)
                    cinfo(icell)%gnumnode(ii, jj, kk) = plotnodes
                    edinfo(iedge)%gedgenode(enode) = plotnodes
                    gnode_factor(plotnodes) = gnode_factor(plotnodes) + 1
                end if

            end do

            if (isedgenod(iedge) == 0) isedgenod(iedge) = 1

        end do

        do k = 1, 6
            iface = IC2F(icell, k)
            select case (k)
            case (1)
                Np1 = Ndim(1)
                Np2 = Ndim(2)
            case (2)
                Np1 = Ndim(1)
                Np2 = Ndim(2)
            case (3)
                Np1 = Ndim(1)
                Np2 = Ndim(3)
            case (4)
                Np1 = Ndim(1)
                Np2 = Ndim(3)
            case (5)
                Np1 = Ndim(2)
                Np2 = Ndim(3)
            case (6)
                Np1 = Ndim(2)
                Np2 = Ndim(3)
            end select

            do mm = 1, Np1 - 1
            do nn = 1, Np2 - 1
                select case (k)
                case (1)
                    ii = mm + 1
                    jj = nn + 1
                    kk = 1
                case (2)
                    ii = mm + 1
                    jj = nn + 1
                    kk = Ndim(3) + 1
                case (3)
                    ii = mm + 1
                    jj = 1
                    kk = nn + 1
                case (4)
                    ii = mm + 1
                    jj = Ndim(2) + 1
                    kk = nn + 1
                case (5)
                    ii = 1
                    jj = mm + 1
                    kk = nn + 1
                case (6)
                    ii = Ndim(1) + 1
                    jj = mm + 1
                    kk = nn + 1
                end select

                xi = dble(ii - 1)/dble(Ndim(1))
                eta = dble(jj - 1)/dble(Ndim(2))
                beta = dble(kk - 1)/dble(Ndim(3))

                call Coor_transfinite(xxs, xi, eta, beta, rx)

                if (isfacenod(iface) == 1) then
                    checkmatch = 0
                    Npp = shape(finfo(iface)%gfacenode)
                    do exnn = 1, Npp(1)
                    do exmm = 1, Npp(2)
                        gnid = finfo(iface)%gfacenode(exnn, exmm)
                        if (distcalc(rx, gnid) <= tolplot) then
                            ! the nodes are identical
                            cinfo(icell)%gnumnode(ii, jj, kk) = gnid
                            gnode_factor(gnid) = gnode_factor(gnid) + 1
                            checkmatch = 1
                        end if
                    end do
                    end do

                    if (checkmatch == 0) then
                        write (*, *) 'something wrong tecplottersetup, face'
                    end if
                else
                    if (mm .eq. 1 .and. nn .eq. 1) then
                        allocate (finfo(iface)%gfacenode(Np1, Np2))
                        finfo(iface)%gfacenode(:,:) = 0
                    end if
                    plotnodes = plotnodes + 1
                    plotX(1, plotnodes) = rx(1)
                    plotX(2, plotnodes) = rx(2)
                    plotX(3, plotnodes) = rx(3)
                    cinfo(icell)%gnumnode(ii, jj, kk) = plotnodes
                    finfo(iface)%gfacenode(mm, nn) = plotnodes
                    gnode_factor(plotnodes) = gnode_factor(plotnodes) + 1
                end if
            end do
            end do
            if (isfacenod(iface) == 0) isfacenod(iface) = 1
        end do

        do kk = 2, Ndim(3)
        do jj = 2, Ndim(2)
        do ii = 2, Ndim(1)
            xi = dble(ii - 1)/dble(Ndim(1))
            eta = dble(jj - 1)/dble(Ndim(2))
            beta = dble(kk - 1)/dble(Ndim(3))
            call Coor_transfinite(xxs, xi, eta, beta, rx)
            plotnodes = plotnodes + 1
            plotX(1, plotnodes) = rx(1)
            plotX(2, plotnodes) = rx(2)
            plotX(3, plotnodes) = rx(3)
            cinfo(icell)%gnumnode(ii, jj, kk) = plotnodes
            gnode_factor(plotnodes) = gnode_factor(plotnodes) + 1
        end do
        end do
        end do

        do kk = 1, Ndim(3)
        do jj = 1, Ndim(2)
        do ii = 1, Ndim(1)
            plotcells = plotcells + 1
            connec_c2n(1, plotcells) = cinfo(icell)%gnumnode(ii, jj, kk)
            connec_c2n(2, plotcells) = cinfo(icell)%gnumnode(ii + 1, jj, kk)
            connec_c2n(3, plotcells) = cinfo(icell)%gnumnode(ii + 1, jj + 1, kk)
            connec_c2n(4, plotcells) = cinfo(icell)%gnumnode(ii, jj + 1, kk)
            connec_c2n(5, plotcells) = cinfo(icell)%gnumnode(ii, jj, kk + 1)
            connec_c2n(6, plotcells) = cinfo(icell)%gnumnode(ii + 1, jj, kk + 1)
            connec_c2n(7, plotcells) = cinfo(icell)%gnumnode(ii + 1, jj + 1, kk + 1)
            connec_c2n(8, plotcells) = cinfo(icell)%gnumnode(ii, jj + 1, kk + 1)
        end do
        end do
        end do

    end do

    if (Ncell_c .ne. plotcells) print *, 'cell number cannot match !'
    if (Nnode_c .ne. plotnodes) print *, 'vrt number cannot match !'

    print *, 'total cells=', plotcells
    print *, 'total vertices=', plotnodes

contains

    DOUBLE PRECISION FUNCTION distcalc(xx, gnid)
        use setup
        IMPLICIT NONE

        integer, intent(in) :: gnid
        double precision, intent(in) :: xx(3)

        distcalc = sqrt((xx(1) - plotX(1, gnid))**2 &
                        + (xx(2) - plotX(2, gnid))**2 &
                        + (xx(3) - plotX(3, gnid))**2)

        distcalc = abs(distcalc)

    END FUNCTION distcalc

end subroutine refine
