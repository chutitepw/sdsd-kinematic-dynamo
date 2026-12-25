    subroutine tecplotter
    use setup
    implicit none    
    
    integer :: fh,IV,IC
    character(64) :: filename

    filename = 'tec_mesh.dat'

    fh = 10
    OPEN(fh,FILE=filename)
      WRITE(fh,*) 'TITLE = "Nonconforming Mesh"'
      WRITE(fh,*) 'VARIABLES = "X" "Y" "Z"'
      WRITE(fh,100) 'ZONE NODES=',plotnodes,',ELEMENTS=',plotcells,&
      ',DATAPACKING=POINT,ZONETYPE=FEBRICK'
100   FORMAT(A11,I10,A10,I10,A35)

    do IV = 1,plotnodes
        WRITE(fh,*) plotX(1:3,IV)
    end do

    do IC = 1,plotcells
        WRITE(fh,*) connec_c2n(1:8,IC)
    end do

    close(fh)

    end subroutine tecplotter


    subroutine write_cell_data
    use setup
    implicit none

    character(64) :: filename
    integer :: fh
    integer :: IC

    filename = 'sun.cel'
    fh = 100
    open(fh,file=filename,status='unknown')

    do IC = 1,plotcells
        write(fh,FMT="(I8,8I8,2I5)") IC,connec_c2n(1:8,IC),4,20
    end do

    end subroutine write_cell_data

    subroutine write_vrt_data
    use setup
    implicit none

    character(64) :: filename
    integer :: fh
    integer :: IV

    filename = 'sun.vrt'
    fh = 200
    open(fh,file=filename,status='unknown')
    do IV = 1,plotnodes
        write(fh,FMT="(I9,6X,3(D24.16,1X))") IV,plotX(1:3,IV)
    end do

    end subroutine write_vrt_data