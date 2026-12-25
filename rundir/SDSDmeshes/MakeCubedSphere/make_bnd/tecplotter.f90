    SUBROUTINE tecplotter
    use setup
    IMPLICIT NONE
    
    character(64) :: filename
    integer :: fh,IC,IV
    integer :: Rcycle
    
    filename = 'sun_mesh.dat'

    PRINT *,'starting to write data to tecplot data file'
    fh = 2000
    OPEN(fh,FILE=filename)
      WRITE(fh,*) 'TITLE = "Nonconforming Mesh"'
      WRITE(fh,*) 'VARIABLES = "X" "Y" "Z"'
      WRITE(fh,3000) 'ZONE NODES=',NVERT,',ELEMENTS=',NCELL,&
      ',DATAPACKING=POINT,ZONETYPE=FEBRICK'
3000  FORMAT(A11,I10,A10,I10,A35)

    do IV = 1,NVERT
        WRITE(fh,*) XV(IV),YV(IV),ZV(IV)
    end do

    do IC = 1,NCELL
        write(fh,*) (IVCELL(IC,1:8))
    end do

    close(fh)

    END SUBROUTINE tecplotter