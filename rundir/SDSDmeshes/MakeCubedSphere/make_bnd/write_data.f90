    SUBROUTINE write_metis
    use setup
    IMPLICIT NONE

    character(64) :: filename
    integer :: fh
    integer :: IC

    filename = 'sun.mts'
    fh = 2100
    OPEN(fh,FILE=filename,status='unknown')
    WRITE(fh,FMT="(I10)") NCELL
    do IC = 1,NCELL
        WRITE(fh,FMT="(8I8)") (IVCELL(IC,1:8))
    end do
    CLOSE(fh)

    END SUBROUTINE write_metis


    SUBROUTINE write_cell_data
    use setup
    IMPLICIT NONE

    character(64) :: filename
    integer :: fh
    integer :: IC

    filename = 'sun.cel'
    fh = 2200
    OPEN(fh,FILE=filename,status='unknown')

    do IC = 1,NCELL
        WRITE(fh,FMT="(I8,8I8,2I5)") IC,(IVCELL(IC,1:8)),4,20
    end do

    CLOSE(fh)

    END SUBROUTINE write_cell_data


    SUBROUTINE write_vrt_data
    use setup
    IMPLICIT NONE
    
    character(64) :: filename
    integer :: fh
    integer :: IV

    filename = 'sun.vrt'
    fh = 2300
    OPEN(fh,FILE=filename,status='unknown')
    do IV = 1,NVERT
        write(fh,FMT="(I9,6X,3(D20.12,1X))") IV,XV(IV),YV(IV),ZV(IV)
    end do

    END SUBROUTINE write_vrt_data

    SUBROUTINE write_bnd_data
    use setup
    implicit none
    
    integer :: iface,iv,IB,k,NINLET,NOUTLET,fh,ic
    double precision :: xxf(3,4),radius(4),tol
    character(64) :: filename
    double precision :: RINLET,ROUTLET
    
    filename = 'sun.bnd'
    tol = 0.2d0*1d8
    IB = 0
    NINLET = 0
    NOUTLET = 0
    RINLET = rin*1d8
    ROUTLET = rout*1d8

    open(fh,FILE=filename,status='unknown')

    do iface = 1,NFACE
        ic = IF2C(iface,2)
        if (ic.eq.0) then
        do k = 1,4
            iv = IF2V(iface,k)
            xxf(1,k) = XV(iv)
            xxf(2,k) = YV(iv)
            xxf(3,k) = ZV(iv)
            radius(k) = norm2(xxf(1:3,k))
        end do
        if ((abs(radius(1)-RINLET).LT.tol).and.(abs(radius(2)-RINLET).LT.tol)&
        .and.(abs(radius(3)-RINLET)).LT.tol.and.(abs(radius(4)-RINLET).LT.tol)) then
            NINLET = NINLET + 1
            IB = IB + 1
            write(fh,100) IB,(IF2V(iface,1:4)),1,0,"INLE"
100         FORMAT(I8,6X,4I9,6X,I1,6X,I1,6X,A4)
        else if ((abs(radius(1)-ROUTLET).LT.tol).and.(abs(radius(2)-ROUTLET).LT.tol)&
            .and.(abs(radius(3)-ROUTLET).LT.tol).and.(abs(radius(4)-ROUTLET).LT.tol)) then
            NOUTLET = NOUTLET + 1
            IB = IB + 1
            write(fh,100) IB,(IF2V(iface,1:4)),2,0,"OUTL"    
        else
            print *,radius(1:4),'iface',iface
        end if
        end if
    end do

    print *,'number of boundaries defined =',IB
    print *,'NINLET=',NINLET
    print *,'NOUTLET=',NOUTLET

    END SUBROUTINE write_bnd_data

    
    SUBROUTINE write_cell_tag_data
    use setup
    IMPLICIT NONE

    character(64) :: filename
    integer :: fh

    filename = 'flow_sphere.ctag'
    fh = 2310
    OPEN(fh,FILE=filename,status='unknown')

    WRITE(fh,FMT="(3I10)") 1,NCELL,0

    END SUBROUTINE write_cell_tag_data


    