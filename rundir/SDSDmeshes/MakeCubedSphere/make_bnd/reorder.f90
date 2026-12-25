    SUBROUTINE REORDER
    use setup
    IMPLICIT NONE
    
    integer :: IV,IV2,NV,IC
    double precision :: X,Y,Z,radius
    double precision,allocatable :: XV_tmp(:),YV_tmp(:),ZV_tmp(:)
    double precision,parameter :: tol = 1d-10*10d7
    integer,allocatable :: ori2ord(:)

    allocate(ori2ord(NVERT))
    allocate(XV_tmp(NVERT),YV_tmp(NVERT),ZV_tmp(NVERT))

    DO IV = 1,NVERT
      ori2ord(IV) = 0
    END DO

    NV = 0
    DO IV = 1,NVERT
      if (mod(IV,10000)==1) print *,'completed merging',IV,'vertices'
      IF (ori2ord(IV).EQ.0) THEN
        NV = NV + 1
        ori2ord(IV) = NV
        X = XV(IV)
        Y = YV(IV)
        Z = ZV(IV)
        XV_tmp(NV) = X
        YV_tmp(NV) = Y
        ZV_tmp(NV) = Z
        DO IV2 = 1,NVERT
          IF (ori2ord(IV2).EQ.0) THEN
            IF ( (ABS(X-XV(IV2)).LT.tol).AND.(ABS(Y-YV(IV2)).LT.tol)&
            .AND.(ABS(Z-ZV(IV2)).LT.tol).AND.(IV.NE.IV2) ) THEN
              ori2ord(IV2) = NV
            END IF
          END IF
        END DO
      END IF
    END DO

    WRITE(*,*) 'after merging, there are',NV,'vertices'

    DO IV = 1,NVERT
      IF (ori2ord(IV).EQ.0) PRINT *,'something wrong'
    END DO

    DEALLOCATE(XV,YV,ZV)
    ALLOCATE(XV(NV),YV(NV),ZV(NV))
    XV(1:NV) = XV_tmp(1:NV)
    YV(1:NV) = YV_tmp(1:NV)
    ZV(1:NV) = ZV_tmp(1:NV)
    DEALLOCATE(XV_tmp,YV_tmp,ZV_tmp)
    NVERT = NV

    DO IC = 1,NCELL
      DO IV = 1,8
        IVCELL(IC,IV) = ori2ord(IVCELL(IC,IV))
      END DO
    END DO
      
    END SUBROUTINE REORDER