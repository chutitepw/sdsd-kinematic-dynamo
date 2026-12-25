SUBROUTINE PROCINTFLUX

    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    integer :: icright, faml, famr
    integer :: ifpl, jfpl, ifpr, jfpr, ic, sp, ifinter, sign_l, sign_r
    integer :: kfpl, kfpr, nfp, mfp, count
    integer :: k, MLENGTH, mfprm, nfprm, M, IB, I, bndOnProc
    INTEGER :: TAG, DEST, SOURCE, IC2, ivar
    INTEGER :: REQHANDLE(NPROCCOMM), ISTAT(MPI_STATUS_SIZE, NPROCCOMM)

    double precision, dimension(numv)  :: Qs, Fnl, Fnr, Qfl, Qfr
    double precision, dimension(3)  :: preUl, preUr
    double precision, dimension(3)  :: normf
    double precision                :: eigv

    double precision, dimension(:), allocatable :: temp

    double precision, allocatable :: RBUFC(:, :), Qflc(:, :, :, :), Qfrc(:, :, :, :), &
        preUlc(:, :, :, :), preUrc(:, :, :, :)

    !$acc routine(getrusanovflux) seq

    MLENGTH = N*N*(numv + 3)

    allocate (temp(MLENGTH*MAXCOMMINT), RBUFC(MLENGTH*MAXCOMMINT, NPROCCOMM))
    allocate (Qflc(numv, N, N, NPROCINT), Qfrc(numv, N, N, NPROCINT))
    allocate (preUlc(3, N, N, NPROCINT), preUrc(3, N, N, NPROCINT))
    !$acc enter data create(temp, RBUFC, Qflc, Qfrc, preUlc, preUrc)

! FIRST POST NON-BLOCKING RECEIVES
    !$acc host_data use_device(RBUFC)
    do I = 1, NPROCCOMM
        TAG = IBFPROC(COMMWITHIB(I))                     ! should be the first boundary corresponding to the respective processor
        SOURCE = COMMWITH(I)

        CALL MPI_IRECV(RBUFC(1, I), MLENGTH*NPROCINTPERPROC(SOURCE), MPI_DOUBLE_PRECISION, SOURCE, TAG, &
                       MPI_COMM_WORLD, REQHANDLE(I), IERROR)
    end do
    !$acc end host_data
! Then loop over faces and send Qfl

    do I = 1, NPROCCOMM
        !$acc  parallel loop collapse(3) present(Qflc,Q,Gfp2Lfp,Lmat,temp) &
        !$acc& private(Qs) present(IBFPROC,IF2C) &
        !$acc& present(NPROCINTPERPROC,COMMWITH,COMMWITHIB) &
        !$acc& present(preUifp,preUjfp,preUkfp,preUlc)
        do IB = 1, MAXPROCINT
            do nfp = 1, N
            do mfp = 1, N

                if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

                M = 1 + (IB - 1)*N*N*(numv + 3) + (nfp - 1)*N*(numv + 3) + (mfp - 1)*(numv + 3)

                bndOnProc = COMMWITHIB(I) - 1 + IB
                K = IBFPROC(bndOnProc)
                ic = IF2C(K, 1)

                faml = Gfp2Lfp(3, mfp, nfp, K)

                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)

                Qflc(1:numv, mfp, nfp, bndOnProc) = 0.0d0
                preUlc(1:3, mfp, nfp, bndOnProc) = 0.d0
                
                if (faml == 1) then

                    preUlc(:, mfp, nfp, bndOnProc) = &
                        preUlc(:, mfp, nfp, bndOnProc) + preUifp(:, ifpl, jfpl, kfpl, ic)

                    do sp = 1, N
                        Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                        Qflc(1:numv, mfp, nfp, bndOnProc) = &
                            Qflc(1:numv, mfp, nfp, bndOnProc) + Qs(1:numv)*Lmat(ifpl, sp)
                    end do

                else if (faml == 2) then

                    preUlc(:, mfp, nfp, bndOnProc) = &
                        preUlc(:, mfp, nfp, bndOnProc) + preUjfp(:, ifpl, jfpl, kfpl, ic)

                    do sp = 1, N
                        Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                        Qflc(1:numv, mfp, nfp, bndOnProc) = &
                            Qflc(1:numv, mfp, nfp, bndOnProc) + Qs(1:numv)*Lmat(jfpl, sp)
                    end do

                else

                    preUlc(:, mfp, nfp, bndOnProc) = &
                        preUlc(:, mfp, nfp, bndOnProc) + preUkfp(:, ifpl, jfpl, kfpl, ic)

                    do sp = 1, N
                        Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                        Qflc(1:numv, mfp, nfp, bndOnProc) = &
                            Qflc(1:numv, mfp, nfp, bndOnProc) + Qs(1:numv)*Lmat(kfpl, sp)
                    end do

                end if

                do ivar = 1, 3
                    temp(M + ivar - 1) = preUlc(ivar, mfp, nfp, bndOnProc)
                end do

                M = M + 3

                do ivar = 1, numv
                    temp(M + ivar - 1) = Qflc(ivar, mfp, nfp, bndOnProc)
                end do

            end do  ! do loop over points on interface
            end do  ! do loop over points on interface

        end do  ! do loop over processor interface faces

        !$acc host_data use_device(temp)
        TAG = PROCINT2F_PROC(COMMWITHIB(I))
        DEST = COMMWITH(I)

        CALL MPI_SEND(temp(1), MLENGTH*NPROCINTPERPROC(DEST), MPI_DOUBLE_PRECISION, DEST, TAG, &
                      MPI_COMM_WORLD, IERROR)
        !$acc end host_data

    end do  ! do loop over communicating processors

! ----------------------------------------------------------
    CALL MPI_WAITALL(NPROCCOMM, REQHANDLE, ISTAT, IERROR)
! ------------------------------------------------------------

! Now receive the information and store in appropriate Qfr

    !$acc  parallel loop collapse(4) present(map1,Qfrc,RBUFC,preUrc) &
    !$acc& present(NPROCINTPERPROC,COMMWITH,COMMWITHIB)
    do I = 1, NPROCCOMM
    do IB = 1, MAXPROCINT
! Loop over remote values of mfp and nfp
        do nfprm = 1, N
        do mfprm = 1, N

            if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

            M = 1 + (IB - 1)*N*N*(3 + numv) + (nfprm - 1)*N*(3 + numv) + (mfprm - 1)*(3 + numv)

            k = COMMWITHIB(I) - 1 + IB

! Local values of mfp and nfp
            mfp = map1(1, mfprm, nfprm, k)
            nfp = map1(2, mfprm, nfprm, k)
            ! Now we have all the left information
            ! Need to receive Qfr

            do ivar = 1, 3
                preUrc(ivar, mfp, nfp, k) = RBUFC(M + ivar - 1, I)
            end do

            M = M + 3

            do ivar = 1, numv
                Qfrc(ivar, mfp, nfp, k) = RBUFC(M + ivar - 1, I)
            end do

        end do
        end do
    end do
    end do
! -----------------------------------------------------
! Now that we have Qfl and Qfr, we can call getrusanov
! -----------------------------------------------------

    !$acc  parallel loop collapse(3) present(Gfp2Lfp,IF2C,IBFPROC,S1,S2,S3,Qflc,Qfrc,preUlc,preUrc) &
    !$acc& present(F1,G2,H3,Qvfi,Qvfj,Qvfk) private(normf,Fnl,Fnr,Qfl,Qfr,preUl,preUr)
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
!
! Qfl has already been calculated so don't need
! to do anything except calculating S1,S2 and S3

            sign_l = 1

            if (faml == 1) then
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)
                if (ifpl == 1) sign_l = -1
            else if (faml == 2) then
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)
                if (jfpl == 1) sign_l = -1
            else
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)
                if (kfpl == 1) sign_l = -1
            end if

            ! Now we have all the left information

            if (IF2C(K, 4) .eq. 2 .OR. &
                IF2C(K, 4) .eq. 4 .OR. IF2C(K, 4) .eq. 6) then
                sign_r = -1
            else
                sign_r = 1
            end if

            preUl(:) = preUlc(:, mfp, nfp, IB)
            preUr(:) = preUrc(:, mfp, nfp, IB)

            Qfl(1:numv) = Qflc(1:numv, mfp, nfp, IB)
            Qfr(1:numv) = Qfrc(1:numv, mfp, nfp, IB)

            CALL getrusanovflux(preUl, preUr, Qfl, Qfr, Fnl, Fnr, &
                                normf, sign_l, sign_r, eigv)

            if (faml == 1) then
                F1(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else if (faml == 2) then
                G2(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else
                H3(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            end if

            if (faml == 1) then
                Qvfi(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else if (faml == 2) then
                Qvfj(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            else
                Qvfk(1:numv, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
            end if

        end do  ! do loop over points on interface
        end do  ! do loop over points on interface
    end do  ! do loop over processor interface faces

    !$acc exit data delete(temp, RBUFC)
    !$acc exit data delete(Qflc, Qfrc)
    !$acc exit data delete(preUlc, preUrc)
    deallocate (temp, RBUFC)
    deallocate (Qflc, Qfrc)
    deallocate (preUlc, preUrc)

END SUBROUTINE PROCINTFLUX

SUBROUTINE PROCINTVISFLUX

    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    integer :: icright, ifacelc, ifacerc, faml, famr
    integer :: ifpl, jfpl, ifpr, jfpr, ic, iface, sp, ifinter, sign_l, sign_r
    integer :: kfpl, kfpr, nfp, mfp, count, I
    integer :: K, MLENGTH, mfprm, nfprm, M, bndOnProc
    INTEGER :: TAG, DEST, SOURCE, IC2, ivar
    INTEGER :: REQHANDLE(NPROCCOMM), ISTAT(MPI_STATUS_SIZE, NPROCCOMM)
    double precision, dimension(numv)  :: Qs, Fnl, Fnr, Qfl, Qfr, Qfl2, Qfr2, Qfl3, Qfr3
    double precision, dimension(3)  :: normf
    double precision                :: eigv

    double precision, dimension(:), allocatable :: temp

    double precision, allocatable :: RBUF3C(:, :), Qflc(:, :, :, :), &
        Qfrc(:, :, :, :), Qfl2c(:, :, :, :), Qfr2c(:, :, :, :), Qfl3c(:, :, :, :), &
        Qfr3c(:, :, :, :)

    MLENGTH = N*N*numv*3

    allocate (temp(MLENGTH*MAXPROCINT))
    allocate (RBUF3C(MLENGTH*MAXPROCINT, NPROCCOMM))
    allocate (Qflc(numv, N, N, NPROCINT), Qfrc(numv, N, N, NPROCINT))
    allocate (Qfl2c(numv, N, N, NPROCINT), Qfr2c(numv, N, N, NPROCINT))
    allocate (Qfl3c(numv, N, N, NPROCINT), Qfr3c(numv, N, N, NPROCINT))
    !$acc enter data create(temp, RBUF3C, Qflc, Qfrc)
    !$acc enter data create(Qfl2c, Qfr2c, Qfl3c, Qfr3c)

! FIRST POST NON-BLOCKING RECEIVES

    !$acc host_data use_device(RBUF3C)
    do I = 1, NPROCCOMM
        TAG = IBFPROC(COMMWITHIB(I))
        SOURCE = COMMWITH(I)

        CALL MPI_IRECV(RBUF3C(1, I), MLENGTH*NPROCINTPERPROC(SOURCE), MPI_DOUBLE_PRECISION, SOURCE, TAG, &
                       MPI_COMM_WORLD, REQHANDLE(I), IERROR)
    end do
    !$acc end host_data

! Then loop over faces and send Qfl,Qfl2,Qfl3

    do I = 1, NPROCCOMM
        !$acc  parallel loop collapse(3) present(Qflc,Qfl2c,Qfl3c,nablaQs,Gfp2Lfp,Lmat,temp) &
        !$acc& private(faml,ifpl,jfpl,kfpl,ivar,ic,iface,M) present(IF2C,IBFPROC) &
        !$acc& present(NPROCINTPERPROC,COMMWITH,COMMWITHIB)
        do k = 1, MAXPROCINT
            do nfp = 1, N
            do mfp = 1, N

                if (k .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

                M = 1 + (k - 1)*N*N*3*numv + (nfp - 1)*N*3*numv + (mfp - 1)*3*numv

                bndOnProc = COMMWITHIB(I) - 1 + k
                iface = IBFPROC(bndOnProc)
                ic = IF2C(iface, 1)

                faml = Gfp2Lfp(3, mfp, nfp, iface)

                ifpl = Gfp2Lfp(5, mfp, nfp, iface)
                jfpl = Gfp2Lfp(6, mfp, nfp, iface)
                kfpl = Gfp2Lfp(7, mfp, nfp, iface)

                Qflc(1:numv, mfp, nfp, bndOnProc) = 0.d0
                Qfl2c(1:numv, mfp, nfp, bndOnProc) = 0.d0
                Qfl3c(1:numv, mfp, nfp, bndOnProc) = 0.d0

                if (faml == 1) then

                    do sp = 1, N
                        Qflc(1:numv, mfp, nfp, bndOnProc) = Qflc(1:numv, mfp, nfp, bndOnProc) &
                                                            + nablaQs(1:numv, 1, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                        Qfl2c(1:numv, mfp, nfp, bndOnProc) = Qfl2c(1:numv, mfp, nfp, bndOnProc) &
                                                             + nablaQs(1:numv, 2, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                        Qfl3c(1:numv, mfp, nfp, bndOnProc) = Qfl3c(1:numv, mfp, nfp, bndOnProc) &
                                                             + nablaQs(1:numv, 3, sp, jfpl, kfpl, ic)*Lmat(ifpl, sp)
                    end do

                else if (faml == 2) then

                    do sp = 1, N
                        Qflc(1:numv, mfp, nfp, bndOnProc) = Qflc(1:numv, mfp, nfp, bndOnProc) &
                                                            + nablaQs(1:numv, 1, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                        Qfl2c(1:numv, mfp, nfp, bndOnProc) = Qfl2c(1:numv, mfp, nfp, bndOnProc) &
                                                             + nablaQs(1:numv, 2, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                        Qfl3c(1:numv, mfp, nfp, bndOnProc) = Qfl3c(1:numv, mfp, nfp, bndOnProc) &
                                                             + nablaQs(1:numv, 3, ifpl, sp, kfpl, ic)*Lmat(jfpl, sp)
                    end do

                else

                    do sp = 1, N
                        Qflc(1:numv, mfp, nfp, bndOnProc) = Qflc(1:numv, mfp, nfp, bndOnProc) &
                                                            + nablaQs(1:numv, 1, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)
                        Qfl2c(1:numv, mfp, nfp, bndOnProc) = Qfl2c(1:numv, mfp, nfp, bndOnProc) &
                                                             + nablaQs(1:numv, 2, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)
                        Qfl3c(1:numv, mfp, nfp, bndOnProc) = Qfl3c(1:numv, mfp, nfp, bndOnProc) &
                                                             + nablaQs(1:numv, 3, ifpl, jfpl, sp, ic)*Lmat(kfpl, sp)
                    end do

                end if

                do ivar = 1, numv
                    temp(M + ivar - 1) = Qflc(ivar, mfp, nfp, bndOnProc)
                end do
                M = M + numv

                do ivar = 1, numv
                    temp(M + ivar - 1) = Qfl2c(ivar, mfp, nfp, bndOnProc)
                end do
                M = M + numv

                do ivar = 1, numv
                    temp(M + ivar - 1) = Qfl3c(ivar, mfp, nfp, bndOnProc)
                end do

            end do  ! do loop over points on interface,mfp
            end do  ! do loop over points on interface,nfp

        end do  ! do loop over processor interface faces

        TAG = PROCINT2F_PROC(COMMWITHIB(I))
        DEST = COMMWITH(I)

        !$acc host_data use_device(temp)
        CALL MPI_SEND(temp(1), MLENGTH*NPROCINTPERPROC(DEST), MPI_DOUBLE_PRECISION, DEST, TAG, &
                      MPI_COMM_WORLD, IERROR)
        !$acc end host_data

    end do  ! do loop over communicating processors

! ----------------------------------------------------------
    CALL MPI_WAITALL(NPROCCOMM, REQHANDLE, ISTAT, IERROR)
! ------------------------------------------------------------

! Now receive the information and store in appropriate Qfr

    !$acc parallel loop collapse(4) present(map1,Qfrc,Qfr2c,Qfr3c,RBUF3C) private(M) &
    !$acc& present(NPROCINTPERPROC,COMMWITH,COMMWITHIB)
    do I = 1, NPROCCOMM
    do K = 1, MAXPROCINT
        ! Loop over remote values of mfp and nfp
        do nfprm = 1, N
        do mfprm = 1, N

            if (K .gt. NPROCINTPERPROC(COMMWITH(I))) cycle

            M = 1 + (K - 1)*N*N*3*numv + (nfprm - 1)*N*3*numv + (mfprm - 1)*3*numv

            bndOnProc = COMMWITHIB(I) - 1 + K

            ! Local values of mfp and nfp
            mfp = map1(1, mfprm, nfprm, bndOnProc)
            nfp = map1(2, mfprm, nfprm, bndOnProc)

            ! Now we have all the left information
            ! Need to receive Qfr

            do ivar = 1, numv
                Qfrc(ivar, mfp, nfp, bndOnProc) = RBUF3C(M + ivar - 1, I)
            end do
            M = M + numv

            do ivar = 1, numv
                Qfr2c(ivar, mfp, nfp, bndOnProc) = RBUF3C(M + ivar - 1, I)
            end do
            M = M + numv

            do ivar = 1, numv
                Qfr3c(ivar, mfp, nfp, bndOnProc) = RBUF3C(M + ivar - 1, I)
            end do

        end do
        end do
    end do
    end do

! -----------------------------------------------------
! Now that we have Qfl,Qfl2,Qfl3 and Qfr,Qfr2,Qfr3 we can calculate nablaQvf
! -----------------------------------------------------
    !$acc  parallel loop collapse(3) present(Gfp2Lfp,IF2C,IBFPROC,Qflc,Qfrc,nablaQvfi,nablaQvfj,nablaQvfk) &
    !$acc& present(Qfl2c,Qfr2c,Qfl3c,Qfr3c) private(Qfl,Qfr,Qfl2,Qfr2,Qfl3,Qfr3)
    do k = 1, NPROCINT
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFPROC(k)
            ic = IF2C(iface, 1)
            icright = IF2C(iface, 2)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            Qfl(1:numv) = Qflc(1:numv, mfp, nfp, K)
            Qfl2(1:numv) = Qfl2c(1:numv, mfp, nfp, K)
            Qfl3(1:numv) = Qfl3c(1:numv, mfp, nfp, K)

            Qfr(1:numv) = Qfrc(1:numv, mfp, nfp, K)
            Qfr2(1:numv) = Qfr2c(1:numv, mfp, nfp, K)
            Qfr3(1:numv) = Qfr3c(1:numv, mfp, nfp, K)

            if (faml == 1) then

                nablaQvfi(1:numv, 1, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfi(1:numv, 2, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfi(1:numv, 3, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)

            else if (faml == 2) then

                nablaQvfj(1:numv, 1, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfj(1:numv, 2, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfj(1:numv, 3, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)

            else

                nablaQvfk(1:numv, 1, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl(1:numv) + 0.5d0*Qfr(1:numv)
                nablaQvfk(1:numv, 2, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl2(1:numv) + 0.5d0*Qfr2(1:numv)
                nablaQvfk(1:numv, 3, ifpl, jfpl, kfpl, ic) = &
                    0.5d0*Qfl3(1:numv) + 0.5d0*Qfr3(1:numv)

            end if

        end do  ! do loop over points on interface, mfp
        end do  ! do loop over points on interface, nfp
    end do  ! do loop over processor interface faces

    !$acc exit data delete(temp)
    !$acc exit data delete(RBUF3C, Qflc, Qfrc, Qfl2c, Qfr2c, Qfl3c, Qfr3c)
    deallocate (temp)
    deallocate (RBUF3C, Qflc, Qfrc, Qfl2c, Qfr2c, Qfl3c, Qfr3c)

END SUBROUTINE PROCINTVISFLUX
