     SUBROUTINE READ_INPUT
     use setup
     IMPLICIT NONE

     write(*,*) '----------------------------------'
     write(*,*) 'reading input ...'

     OPEN(10,FILE='QUAD.INP.1')
     READ(10,*)
     READ(10,*)
     READ(10,*) NAMECEL
     READ(10,*) NAMEVRT
     READ(10,*) NAMEVRT20
     READ(10,*)
     READ(10,*) transfinite_mapping
     READ(10,*)
     READ(10,*) Rsphere
     READ(10,*) ax
     READ(10,*) ax_
     READ(10,*) ay
     READ(10,*) ay_
     READ(10,*) az
     READ(10,*) az_
     CLOSE(10)

     OPEN(11,FILE='QUAD.INP')
     READ(11,*)
     READ(11,*)
     READ(11,*) rin
     READ(11,*) rout
     CLOSE(11)

     END SUBROUTINE READ_INPUT


     SUBROUTINE READ_CELL_DATA
     use setup
     IMPLICIT NONE

     INTEGER :: I,K,IC,ICKEY,ICTYPE,IOERR

     ! Let processor 0 open and read content of NAMECEL
     ! go through the file to get total number of cells and read the cell data
     
     write(*,*) 'reading global cell data'
     I = 0
     IOERR = 0
     OPEN(20,FILE=NAMECEL)
     DO WHILE (IOERR.EQ.0)
       READ(20,*,iostat=IOERR)
       I = I + 1
     END DO
     CLOSE(20)
     NCELL=I-1
     WRITE(*,*) 'Global number of cells=',NCELL
     ALLOCATE(IVCELL(NCELL,8))
     OPEN(20,FILE=NAMECEL)
     DO I = 1,NCELL
       READ(20,*) IC,(IVCELL(IC,K),K=1,8),ICTYPE,ICKEY
     END DO
     CLOSE(20)

     END SUBROUTINE READ_CELL_DATA


     SUBROUTINE READ_VRT_DATA
     use setup
     IMPLICIT NONE

     INTEGER :: I,IV,IOERR
     double precision :: Rscale
     
     Rscale = 1d8

     WRITE(*,*) 'reading global vert data'
     I = 0
     IOERR = 0
     OPEN(30,FILE=NAMEVRT)
     DO WHILE(IOERR.EQ.0)
       read(30,*,iostat=IOERR)
       I = I+1
     END DO
     CLOSE(30)
     NVERT=I-1
     WRITE(*,*) 'Global number of vertices=',NVERT
     ALLOCATE(XV(NVERT),YV(NVERT),ZV(NVERT))
     OPEN(30,FILE=NAMEVRT)
     DO I=1,NVERT
       READ(30,*) IV,XV(IV),YV(IV),ZV(IV)
     END DO
     CLOSE(30)
     DO IV=1,NVERT
       XV(IV) = XV(IV)*Rscale
       YV(IV) = YV(IV)*Rscale
       ZV(IV) = ZV(IV)*Rscale
     END DO

     END SUBROUTINE READ_VRT_DATA


     SUBROUTINE READ_VRT20_DATA
     use setup
     IMPLICIT NONE

     INTEGER :: K,IC
     write(*,*) 'reading global 20vrt data'
     ALLOCATE(XV20(NCELL,20),YV20(NCELL,20),ZV20(NCELL,20))
     OPEN(40,FILE=NAMEVRT20)
     DO IC=1,NCELL
       DO K=1,20
         READ(40,*) XV20(IC,K),YV20(IC,K),ZV20(IC,K)
       END DO
     END DO
     CLOSE(40)

     END SUBROUTINE READ_VRT20_DATA
    
     
  
     








