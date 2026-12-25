! SUBROUTINE divB_CYCLOC
!     use setup3d
!     implicit none
!     include 'mpif.h'

!     integer :: ipair, faml, ifpl, jfpl, kfpl, famr, ifpr, jfpr, kfpr, K, K2, &
!                icleft, icright, ic, sign_l, sign_r, sp, mfpl, nfpl, mfpr, nfpr
!     double precision :: divBfl, divBfr, divBa

!     !$acc parallel loop collapse(3) present(CYC2FPAIR,IF2C,Gfp2Lfp,divBfi,divBfj,divBfk,mapcl)
!     do ipair = 1, NPAIR
!         do nfpl = 1, N
!         do mfpl = 1, N

!             K = CYC2FPAIR(ipair, 1)
!             icleft = IF2C(K, 1)

!             K2 = CYC2FPAIR(ipair, 2)
!             icright = IF2C(K2, 1)

!             faml = Gfp2Lfp(3, mfpl, nfpl, K)
!             ifpl = Gfp2Lfp(5, mfpl, nfpl, K)
!             jfpl = Gfp2Lfp(6, mfpl, nfpl, K)
!             kfpl = Gfp2Lfp(7, mfpl, nfpl, K)

!             ic = icleft

!             if (faml == 1) then
!                 divBfl = divBfi(ifpl, jfpl, kfpl, ic)
!             else if (faml == 2) then
!                 divBfl = divBfj(ifpl, jfpl, kfpl, ic)
!             else if (faml == 3) then
!                 divBfl = divBfk(ifpl, jfpl, kfpl, ic)
!             end if

!             mfpr = mapcl(1, mfpl, nfpl, ipair)
!             nfpr = mapcl(2, mfpl, nfpl, ipair)

!             famr = Gfp2Lfp(3, mfpr, nfpr, K2)
!             ifpr = Gfp2Lfp(5, mfpr, nfpr, K2)
!             jfpr = Gfp2Lfp(6, mfpr, nfpr, K2)
!             kfpr = Gfp2Lfp(7, mfpr, nfpr, K2)
!             ic = icright

!             if (famr == 1) then
!                 divBfr = divBfi(ifpr, jfpr, kfpr, ic)
!             else if (famr == 2) then
!                 divBfr = divBfj(ifpr, jfpr, kfpr, ic)
!             else if (famr == 3) then
!                 divBfr = divBfk(ifpr, jfpr, kfpr, ic)
!             end if

!             divBa = 0.5*(divBfl + divBfr)

!             IF (vismode == 1) THEN

!                 if (faml == 1) then
!                     divBfi(ifpl, jfpl, kfpl, icleft) = divBa
!                 else if (faml == 2) then
!                     divBfj(ifpl, jfpl, kfpl, icleft) = divBa
!                 else
!                     divBfk(ifpl, jfpl, kfpl, icleft) = divBa
!                 end if

!                 if (famr == 1) then
!                     divBfi(ifpr, jfpr, kfpr, icright) = divBa
!                 else if (famr == 2) then
!                     divBfj(ifpr, jfpr, kfpr, icright) = divBa
!                 else
!                     divBfk(ifpr, jfpr, kfpr, icright) = divBa
!                 end if

!             END IF

!         end do
!         end do

!     end do

! END SUBROUTINE divB_CYCLOC

! SUBROUTINE divB_CYCREM

!     use setup3d

!     IMPLICIT NONE
!     include 'mpif.h'

!     integer :: icright, faml, famr
!     integer :: ifpl, jfpl, ifpr, jfpr, ic, sp, ifinter, sign_l, sign_r
!     integer :: kfpl, kfpr, nfp, mfp, count
!     integer :: k, MLENGTH, mfprm, nfprm, M, IB, I, bndOnCyc
!     INTEGER :: TAG, DEST, SOURCE, IC2, ivar
!     INTEGER :: REQHANDLE(NCYCCOMM), ISTAT(MPI_STATUS_SIZE, NCYCCOMM)

!     double precision, allocatable :: RBUFC(:, :), Qflc(:, :, :), &
!         Qfrc(:, :, :)

!     double precision :: divBa

!     double precision, dimension(:), allocatable :: temp

!     MLENGTH = N*N

!     allocate (temp(MLENGTH*MAXCOMMINTCYC), RBUFC(MLENGTH*MAXCOMMINTCYC, NCYCCOMM))
!     allocate (Qflc(N, N, NCYCREM), Qfrc(N, N, NCYCREM))
!     !$acc enter data create(temp, RBUFC, Qflc, Qfrc)

!     ! FIRST POST NON-BLOCKING RECEIVES
!     !$acc host_data use_device(RBUFC)
!     do I = 1, NCYCCOMM
!         TAG = IBFCYCREM(COMMWITHCYCIB(I))
!         SOURCE = COMMWITHCYC(I)

!         CALL MPI_IRECV(RBUFC(1, I), MLENGTH*NCYCREMPERPROC(COMMWITHCYC(I)), MPI_DOUBLE_PRECISION, SOURCE, TAG, &
!                        MPI_COMM_WORLD, REQHANDLE(I), IERROR)
!     end do
!     !$acc end host_data

!     ! Then loop over faces and send Qfl
!     do I = 1, NCYCCOMM
!         !$acc parallel loop collapse(3) present(NCYCREMPERPROC,COMMWITHCYC,COMMWITHCYCIB) &
!         !$acc&present(IBFCYCREM,IF2C,Gfp2Lfp,Qflc,divBfi,divBfj,divBfk,temp)
!         do IB = 1, MAXCYCREM
!             do nfp = 1, N
!             do mfp = 1, N

!                 if (IB .gt. NCYCREMPERPROC(COMMWITHCYC(I))) cycle

!                 M = 1 + (IB - 1)*N*N + (nfp - 1)*N + (mfp - 1)

!                 bndOnCyc = COMMWITHCYCIB(I) - 1 + IB
!                 K = IBFCYCREM(bndOnCyc)
!                 ic = IF2C(K, 1)

!                 faml = Gfp2Lfp(3, mfp, nfp, K)

!                 ifpl = Gfp2Lfp(5, mfp, nfp, K)
!                 jfpl = Gfp2Lfp(6, mfp, nfp, K)
!                 kfpl = Gfp2Lfp(7, mfp, nfp, K)

!                 if (faml == 1) then

!                     Qflc(mfp, nfp, bndOnCyc) = divBfi(ifpl, jfpl, kfpl, ic)

!                 else if (faml == 2) then

!                     Qflc(mfp, nfp, bndOnCyc) = divBfj(ifpl, jfpl, kfpl, ic)

!                 else

!                     Qflc(mfp, nfp, bndOnCyc) = divBfk(ifpl, jfpl, jfpl, ic)

!                 end if

!                 temp(M) = Qflc(mfp, nfp, bndOnCyc)

!             end do  ! do loop over points on interface
!             end do  ! do loop over points on interface

!         end do  ! do loop over processor interface faces

!         TAG = CYCREM2F_PROC(COMMWITHCYCIB(I))
!         DEST = COMMWITHCYC(I)

!         !$acc host_data use_device(temp)
!         ! Now send the buffer
!         CALL MPI_SEND(temp(1), MLENGTH*NCYCREMPERPROC(COMMWITHCYC(I)), MPI_DOUBLE_PRECISION, DEST, TAG, &
!                       MPI_COMM_WORLD, IERROR)
!         !$acc end host_data

!     end do

!     ! ----------------------------------------------------------
!     CALL MPI_WAITALL(NCYCCOMM, REQHANDLE, ISTAT, IERROR)
!     ! ------------------------------------------------------------

!     ! Now receive the information and store in appropriate Qfr

!     !$acc parallel loop collapse(4) present(NCYCREMPERPROC,COMMWITHCYC,COMMWITHCYCIB) &
!     !$acc&present(map2,Qfrc,RBUFC)
!     do I = 1, NCYCCOMM
!         do IB = 1, MAXCYCREM
!             ! Loop over remote values of mfp and nfp
!             do nfprm = 1, N
!             do mfprm = 1, N

!                 if (IB .gt. NCYCREMPERPROC(COMMWITHCYC(I))) cycle

!                 M = 1 + (IB - 1)*N*N + (nfprm - 1)*N + (mfprm - 1)

!                 k = COMMWITHCYCIB(I) - 1 + IB

!                 ! Local values of mfp and nfp
!                 mfp = map2(1, mfprm, nfprm, k)
!                 nfp = map2(2, mfprm, nfprm, k)
!                 ! Now we have all the left information
!                 ! Need to receive Qfr

!                 Qfrc(mfp, nfp, k) = RBUFC(M, I)
!             end do
!             end do
!         end do
!     end do

!     !$acc parallel loop collapse(3) present(IBFCYCREM,IF2C,Gfp2Lfp,Qflc,Qfrc,divBfi,divBfj,divBfk)
!     do IB = 1, NCYCREM

!         do nfp = 1, N
!         do mfp = 1, N

!             K = IBFCYCREM(IB)
!             ic = IF2C(K, 1)
!             icright = IF2C(K, 2)

!             faml = Gfp2Lfp(3, mfp, nfp, K)

!             ifpl = Gfp2Lfp(5, mfp, nfp, K)
!             jfpl = Gfp2Lfp(6, mfp, nfp, K)
!             kfpl = Gfp2Lfp(7, mfp, nfp, K)

!             divBa = 0.5*(Qflc(mfp, nfp, IB) + Qfrc(mfp, nfp, IB))

!             if (faml == 1) then
!                 divBfi(ifpl, jfpl, kfpl, ic) = divBa
!             else if (faml == 2) then
!                 divBfj(ifpl, jfpl, kfpl, ic) = divBa
!             else
!                 divBfk(ifpl, jfpl, kfpl, ic) = divBa
!             end if

!         end do  ! do loop over points on interface
!         end do  ! do loop over points on interface

!     end do  ! do loop over processor interface faces

!     !$acc exit data delete(temp, RBUFC, Qflc, Qfrc)
!     deallocate (temp)
!     deallocate (RBUFC, Qflc, Qfrc)

! END SUBROUTINE divB_CYCREM

SUBROUTINE divB_BC
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: faml, ifpl, jfpl, kfpl, K, icleft, ic, sp, mfpl, nfpl, ifn
    double precision :: divBfl, divBfr, divBa

    ! divergence on the walls is 0

    !$acc parallel loop collapse(3) present(IBFINL,IF2C,Gfp2Lfp,divBfi,divBfj,divBfk) async(1)
    do ifn = 1, NINLET
        do nfpl = 1, N
        do mfpl = 1, N

            K = IBFINL(ifn)
            icleft = IF2C(K, 1)

            faml = Gfp2Lfp(3, mfpl, nfpl, K)
            ifpl = Gfp2Lfp(5, mfpl, nfpl, K)
            jfpl = Gfp2Lfp(6, mfpl, nfpl, K)
            kfpl = Gfp2Lfp(7, mfpl, nfpl, K)

            ic = icleft

            if (faml == 1) then
                divBfl = divBfi(ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                divBfl = divBfj(ifpl, jfpl, kfpl, ic)
            else if (faml == 3) then
                divBfl = divBfk(ifpl, jfpl, kfpl, ic)
            end if

            divBfr = 0.d0

            divBa = 0.5d0*(divBfl + divBfr)

            if (faml == 1) then
                divBfi(ifpl, jfpl, kfpl, icleft) = divBa
            else if (faml == 2) then
                divBfj(ifpl, jfpl, kfpl, icleft) = divBa
            else
                divBfk(ifpl, jfpl, kfpl, icleft) = divBa
            end if

        end do
        end do

    end do

    !$acc parallel loop collapse(3) present(IBFOUT,IF2C,Gfp2Lfp,divBfi,divBfj,divBfk) async(2)
    do ifn = 1, NOUTLET
        do nfpl = 1, N
        do mfpl = 1, N

            K = IBFOUT(ifn)
            icleft = IF2C(K, 1)

            faml = Gfp2Lfp(3, mfpl, nfpl, K)
            ifpl = Gfp2Lfp(5, mfpl, nfpl, K)
            jfpl = Gfp2Lfp(6, mfpl, nfpl, K)
            kfpl = Gfp2Lfp(7, mfpl, nfpl, K)

            ic = icleft

            if (faml == 1) then
                divBfl = divBfi(ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                divBfl = divBfj(ifpl, jfpl, kfpl, ic)
            else if (faml == 3) then
                divBfl = divBfk(ifpl, jfpl, kfpl, ic)
            end if

            divBfr = 0.d0

            divBa = 0.5d0*(divBfl + divBfr)

            if (faml == 1) then
                divBfi(ifpl, jfpl, kfpl, icleft) = divBa
            else if (faml == 2) then
                divBfj(ifpl, jfpl, kfpl, icleft) = divBa
            else
                divBfk(ifpl, jfpl, kfpl, icleft) = divBa
            end if

        end do
        end do

    end do
    !$acc wait

END SUBROUTINE divB_BC

SUBROUTINE divB_interface

    use setup3d

    IMPLICIT NONE

    integer :: icleft, icright, ifacelc, ifacerc, faml, famr
    integer :: ifpl, jfpl, ifpr, jfpr, ic, iface, sp, ifinter, k
    integer :: kfpl, kfpr, nfp, mfp, count

    double precision :: divBa, divBfl, divBfr

    ! calculate the interface fluxes at all interior faces

    !$acc parallel loop collapse(3) present(IBFINTER,IF2C,Gfp2Lfp,divBfi,divBfj,divBfk)
    do ifinter = 1, NINTER
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFINTER(ifinter)
            icleft = IF2C(iface, 1)
            icright = IF2C(iface, 2)

            faml = Gfp2Lfp(3, mfp, nfp, iface)
            famr = Gfp2Lfp(4, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            ic = icleft

            if (faml == 1) then
                divBfl = divBfi(ifpl, jfpl, kfpl, ic)

            else if (faml == 2) then
                divBfl = divBfj(ifpl, jfpl, kfpl, ic)

            else if (faml == 3) then
                divBfl = divBfk(ifpl, jfpl, kfpl, ic)

            end if

            ! lets get the right solution vector at flux point
            ifpr = Gfp2Lfp(8, mfp, nfp, iface)
            jfpr = Gfp2Lfp(9, mfp, nfp, iface)
            kfpr = Gfp2Lfp(10, mfp, nfp, iface)
            ic = icright

            if (famr == 1) then
                divBfr = divBfi(ifpr, jfpr, kfpr, ic)

            else if (famr == 2) then
                divBfr = divBfj(ifpr, jfpr, kfpr, ic)

            else if (famr == 3) then
                divBfr = divBfk(ifpr, jfpr, kfpr, ic)

            end if

            divBa = 0.5d0*(divBfl + divBfr)

            if (faml == 1) then
                divBfi(ifpl, jfpl, kfpl, icleft) = divBa
            else if (faml == 2) then
                divBfj(ifpl, jfpl, kfpl, icleft) = divBa
            else if (faml == 3) then
                divBfk(ifpl, jfpl, kfpl, icleft) = divBa
            end if

            if (famr == 1) then
                divBfi(ifpr, jfpr, kfpr, icright) = divBa
            else if (famr == 2) then
                divBfj(ifpr, jfpr, kfpr, icright) = divBa
            else
                divBfk(ifpr, jfpr, kfpr, icright) = divBa
            end if

        end do  ! do loop over points on interface
        end do  ! do loop over points on interface

    end do  ! do loop over interior faces

END SUBROUTINE divB_interface

SUBROUTINE divB_PROCINT

    use setup3d

    IMPLICIT NONE
    include 'mpif.h'

    integer :: icright, faml, famr
    integer :: ifpl, jfpl, ifpr, jfpr, ic, sp, ifinter, sign_l, sign_r
    integer :: kfpl, kfpr, nfp, mfp, count
    integer :: k, MLENGTH, mfprm, nfprm, M, IB, I, bndOnProc
    INTEGER :: TAG, DEST, SOURCE, IC2, ivar
    INTEGER :: REQHANDLE(NPROCCOMM), ISTAT(MPI_STATUS_SIZE, NPROCCOMM)

    double precision :: divBa
    double precision, dimension(:), allocatable :: temp

    double precision, allocatable :: RBUFC(:, :), Qflc(:, :, :), Qfrc(:, :, :)

    MLENGTH = N*N

    allocate (temp(MLENGTH*MAXPROCINT), RBUFC(MLENGTH*MAXPROCINT, NPROCCOMM))
    allocate (Qflc(N, N, NPROCINT), Qfrc(N, N, NPROCINT))
    !$acc enter data create(temp, RBUFC, Qflc, Qfrc)

    ! FIRST POST NON-BLOCKING RECEIVES

    !$acc host_data use_device(RBUFC)
    do I = 1, NPROCCOMM
        TAG = IBFPROC(COMMWITHIB(I))
        SOURCE = COMMWITH(I)

        CALL MPI_IRECV(RBUFC(1, I), MLENGTH*NPROCINTPERPROC(SOURCE), MPI_DOUBLE_PRECISION, SOURCE, TAG, &
                       MPI_COMM_WORLD, REQHANDLE(I), IERROR)
    end do
    !$acc end host_data

    ! Then loop over faces and send Qfl

    do I = 1, NPROCCOMM
        !$acc parallel loop collapse(3) present(NPROCINTPERPROC,COMMWITH,COMMWITHIB) &
        !$acc&present(IBFPROC,IF2C,Gfp2Lfp,Qflc,divBfi,divBfj,divBfk,temp)
        do IB = 1, MAXPROCINT
            do nfp = 1, N
            do mfp = 1, N

                if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

                M = 1 + (IB - 1)*N*N + (nfp - 1)*N + (mfp - 1)

                bndOnProc = COMMWITHIB(I) - 1 + IB
                K = IBFPROC(bndOnProc)
                ic = IF2C(K, 1)

                faml = Gfp2Lfp(3, mfp, nfp, K)

                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)

                if (faml == 1) then
                    Qflc(mfp, nfp, bndOnProc) = divBfi(ifpl, jfpl, kfpl, ic)

                else if (faml == 2) then
                    Qflc(mfp, nfp, bndOnProc) = divBfj(ifpl, jfpl, kfpl, ic)

                else if (faml == 3) then
                    Qflc(mfp, nfp, bndOnProc) = divBfk(ifpl, jfpl, jfpl, ic)

                end if

                temp(M) = Qflc(mfp, nfp, bndOnProc)

            end do  ! do loop over points on interface
            end do  ! do loop over points on interface

        end do  ! do loop over processor interface faces

        TAG = PROCINT2F_PROC(COMMWITHIB(I))
        DEST = COMMWITH(I)

        !$acc host_data use_device(temp)
        ! Now send the buffer
        CALL MPI_SEND(temp(1), MLENGTH*NPROCINTPERPROC(DEST), MPI_DOUBLE_PRECISION, DEST, TAG, &
                      MPI_COMM_WORLD, IERROR)
        !$acc end host_data

    end do

    ! ----------------------------------------------------------
    CALL MPI_WAITALL(NPROCCOMM, REQHANDLE, ISTAT, IERROR)
    ! ------------------------------------------------------------

    ! Now receive the information and store in appropriate Qfr

    !$acc parallel loop collapse(4) present(NPROCINTPERPROC,COMMWITH,COMMWITHIB) &
    !$acc&present(map1,Qfrc,RBUFC)
    do I = 1, NPROCCOMM
        do IB = 1, MAXPROCINT
            ! Loop over remote values of mfp and nfp
            do nfprm = 1, N
            do mfprm = 1, N

                if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

                M = 1 + (IB - 1)*N*N + (nfprm - 1)*N + (mfprm - 1)

                k = COMMWITHIB(I) - 1 + IB

                ! Local values of mfp and nfp
                mfp = map1(1, mfprm, nfprm, k)
                nfp = map1(2, mfprm, nfprm, k)
                ! Now we have all the left information
                ! Need to receive Qfr
                Qfrc(mfp, nfp, k) = RBUFC(M, I)

            end do
            end do
        end do
    end do
    ! -----------------------------------------------------
    ! Now that we have Qfl and Qfr, we can call getrusanov
    ! -----------------------------------------------------

    !$acc parallel loop collapse(3) present(IBFPROC,IF2C,Gfp2Lfp,Qflc,Qfrc,divBfi,divBfj,divBfk)
    do IB = 1, NPROCINT

        do nfp = 1, N
        do mfp = 1, N

            K = IBFPROC(IB)
            ic = IF2C(K, 1)
            icright = IF2C(K, 2)

            faml = Gfp2Lfp(3, mfp, nfp, K)

            ifpl = Gfp2Lfp(5, mfp, nfp, K)
            jfpl = Gfp2Lfp(6, mfp, nfp, K)
            kfpl = Gfp2Lfp(7, mfp, nfp, K)

            divBa = 0.5*(Qflc(mfp, nfp, IB) + Qfrc(mfp, nfp, IB))

            if (faml == 1) then
                divBfi(ifpl, jfpl, kfpl, ic) = divBa
            else if (faml == 2) then
                divBfj(ifpl, jfpl, kfpl, ic) = divBa
            else if (faml == 3) then
                divBfk(ifpl, jfpl, kfpl, ic) = divBa
            end if

        end do  ! do loop over points on interface
        end do  ! do loop over points on interface

    end do  ! do loop over processor interface faces

    !$acc exit data delete(temp, RBUFC, Qflc, Qfrc)
    deallocate (temp, RBUFC)
    deallocate (Qflc, Qfrc)

END SUBROUTINE divB_PROCINT
