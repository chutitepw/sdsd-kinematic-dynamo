subroutine getSSsolution

    use setup3d
    implicit none
    include "mpif.h"

    integer :: ssiter, sscheckstat
    integer :: ic, ks, js, is, k
    double precision :: ssresidglob, ssresidnorm, ssrbuf(nproc), ssresidfirst, divBcheck, divBlast

    divBlast = 0d0
    sscheckstat = 0
    ssiter = 0

    do while (sscheckstat .ne. 1)

        ssiter = ssiter + 1
        
        if (k_stage == 5) CALL ssFivestageRK
        if (k_stage == 4) CALL ssFourstageRK
        if (k_stage == 33) CALL ssRK_S3P3
        if (k_stage == 43) CALL ssRK_S4P3
        if (k_stage == 53) CALL ssRK_S5P3
        if (k_stage == 63) CALL ssRK_S6P3

        if (mod(ssiter,ssrepiter) .eq. 1) then
            ssresidnorm = 0d0
            !$acc parallel loop collapse(5) copy(ssresidnorm) reduction(+:ssresidnorm) present(resid)
            do ic = 1, NCELL
            do ks = 1, N
            do js = 1, N
            do is = 1, N
                do k = 1, numv
                    ssresidnorm = ssresidnorm + (resid(k, is, js, ks, ic))**2
                end do
            end do
            end do
            end do
            end do
            
            CALL MPI_ALLREDUCE(ssresidnorm, ssresidglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
            ssresidglob = sqrt(ssresidglob/(NCELLGLOB*N*N*N*numv))

            if (ssiter .eq. 1) ssresidfirst = ssresidglob

            if (ssresidglob/ssresidfirst .le. ssresidmin) sscheckstat = 1

            call getGlobDivB(divBcheck)

            if (divBcheck/divBfirst .lt. divBstop) sscheckstat = 1
            ! if (divBcheck/divBfirst .lt. divBstop .and. iter .ne. 0) sscheckstat = 1
            ! if (divBcheck/divBfirst .lt. 1d0 .and. divBcheck .lt. divBlast .and. ssiter .gt. 100) sscheckstat = 1
            ! divBlast = divBcheck

            if (rank .eq. 0 .and. (usess .eq. 4 .or. usess .eq. 3 .or. (usess .eq. 5 .and. iter .eq. 0))) then
                print"(A,i0,A,E8.4,A,E8.4,E8.4)", "ssiter: ",ssiter," ssresid: ",ssresidglob/ssresidfirst,&
                " divB: ",divBcheck,divBcheck/divBfirst
            end if
        end if

        if (ssiter .ge. ssmaxiter) sscheckstat = 1

        call MPI_BARRIER(MPI_COMM_WORLD, IERROR)

    end do

    if (rank .eq. 0) then
        open(15, file='ssDetails.out', position='append')
        write(15,*) ITER, ssiter, ssresidglob/ssresidfirst, divBcheck/divBfirst
        close(15)
    end if

end subroutine getSSsolution

SUBROUTINE sscompresid

    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    integer :: is, js, ks, ic, rfp, ivar
    double precision, dimension(numv) :: dFpsi, dGeta, dHbeta
    double precision :: divB, psi, Bx, By, Bz, ux, uy, uz
    double precision :: dpsidx, dpsidy, dpsidz, divV, c_h

    !$acc parallel loop collapse(5) present(Jac,resid)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            do ivar = 1, numv
                resid(ivar, is, js, ks, ic) = 0d0
            end do
        end do
        end do
        end do
    end do

! ------------------------------------------------------------------------------------------------

    call sscompflux

    !$acc  parallel loop collapse(4) private(dFpsi,dGeta,dHbeta) &
    !$acc& present(resid,Jac,Mmat,F1,G2,H3)
    do ic = 1, NCELL

! need to find the flux derivatives at each solution pt

        do ks = 1, N
        do js = 1, N
        do is = 1, N

            ! compute the dFdpsi derivative
            dFpsi(1:numv) = 0.d0
            do rfp = 1, N + 1
                dFpsi(1:numv) = dFpsi(1:numv) + F1(1:numv, rfp, js, ks, ic)*Mmat(rfp, is)
            end do

            ! compute the dGdeta derivative
            dGeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dGeta(1:numv) = dGeta(1:numv) + G2(1:numv, is, rfp, ks, ic)*Mmat(rfp, js)
            end do

            ! compute the dHdbeta derivative
            dHbeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dHbeta(1:numv) = dHbeta(1:numv) + H3(1:numv, is, js, rfp, ic)*Mmat(rfp, ks)
            end do

            resid(1:numv, is, js, ks, ic) = resid(1:numv, is, js, ks, ic) &
                                            - (dFpsi(1:numv) + dGeta(1:numv) + dHbeta(1:numv))

            resid(1:numv, is, js, ks, ic) = resid(1:numv, is, js, ks, ic)/Jac(is, js, ks, ic)

        end do
        end do
        end do
    end do

    if (eqntype .eq. 1) then
        !$acc parallel loop collapse(4) present(resid,Q,nablaQs,preUsp)
        do ic = 1, NCELL
            do ks = 1, N
            do js = 1, N
            do is = 1, N

                ! divB = nablaQs(1, 1, is, js, ks, ic) + &
                !        nablaQs(2, 2, is, js, ks, ic) + &
                !        nablaQs(3, 3, is, js, ks, ic)

                Bx = Q(1, is, js, ks, ic)
                By = Q(2, is, js, ks, ic)
                Bz = Q(3, is, js, ks, ic)
                psi = Q(4, is, js, ks, ic)

                ux = preUsp(1, is, js, ks, ic)
                uy = preUsp(2, is, js, ks, ic)
                uz = preUsp(3, is, js, ks, ic)

                ! dpsidx = nablaQs(4, 1, is, js, ks, ic)
                ! dpsidy = nablaQs(4, 2, is, js, ks, ic)
                ! dpsidz = nablaQs(4, 3, is, js, ks, ic)

                resid(4, is, js, ks, ic) = resid(4, is, js, ks, ic) - alpha*ssdamp*psi

                ! resid(4, is, js, ks, ic) = resid(4, is, js, ks, ic) - (dpsidx*ux + dpsidy*uy + dpsidz*uz)

            end do
            end do
            end do
        end do
    else if (eqntype .eq. 2) then
        !$acc parallel loop collapse(4) present(resid,Q,nablaQs,divVsp,preUsp)
        do ic = 1, NCELL
            do ks = 1, N
            do js = 1, N
            do is = 1, N
                
                ! divB = nablaQs(1, 1, is, js, ks, ic) + &
                ! nablaQs(2, 2, is, js, ks, ic) + &
                ! nablaQs(3, 3, is, js, ks, ic)

                divV = divVsp(is, js, ks, ic)

                Bx = Q(1, is, js, ks, ic)
                By = Q(2, is, js, ks, ic)
                Bz = Q(3, is, js, ks, ic)
                psi = Q(4, is, js, ks, ic)

                ux = preUsp(1, is, js, ks, ic)
                uy = preUsp(2, is, js, ks, ic)
                uz = preUsp(3, is, js, ks, ic)

                ! c_h = wspd + wspd*sqrt(ux**2+uy**2+uz**2) - sqrt(ux**2+uy**2+uz**2)
                c_h = wspd*umax_g
                ! c_h = wspd + sqrt(ux**2+uy**2+uz**2)

                resid(4, is, js, ks, ic) = resid(4, is, js, ks, ic) + divV*0.5d0*psi
                resid(4, is, js, ks, ic) = resid(4, is, js, ks, ic) - psi*sigma*ssdamp*c_h / Jac(is,js,ks,ic)**(1d0/3d0)

            end do
            end do
            end do
        end do
    else
        stop "eqntype must be 1 or 2"
    end if

END SUBROUTINE sscompresid

SUBROUTINE sscompflux

    use setup3d

    IMPLICIT NONE
    include 'mpif.h'

    integer :: ic, ifp, jfp, kfp, sp
    double precision, dimension(numv) :: Qf, Qs, F, G, H, Qv, Fv, Gv, Hv, Qf2, Qf3
    double precision, dimension(3) :: preU
    double precision :: nablaQ(numv, 3), etause, magnorm
    double precision :: normf(3), nx, ny, nz, divBf
    integer :: mfp, nfp, ifn, sign_r, iface, ifpl, jfpl, kfpl, faml

    !$acc routine (ssgetIfluxvectors) seq
    
    !$acc  parallel loop collapse(4) present(Lmat,Q,S1,F1,Qvfi,preUifp) &
    !$acc& private (Qf,Qs,F,G,H,preU) async(1)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 1, N
        do ifp = 2, N

            preU(:) = preUifp(:, ifp, jfp, kfp, ic)

            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, sp, jfp, kfp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(ifp, sp)
            end do
            if (vismode == 1) Qvfi(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
            CALL ssgetIfluxvectors(preU, Qf, F, G, H)
            F1(1:numv, ifp, jfp, kfp, ic) = F(1:numv)*S1(1, 1, ifp, jfp, kfp, ic) &
                                            + G(1:numv)*S1(1, 2, ifp, jfp, kfp, ic) &
                                            + H(1:numv)*S1(1, 3, ifp, jfp, kfp, ic)
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) present(Lmat,Q,S2,G2,Qvfj,preUjfp) &
    !$acc& private (Qf,Qs,F,G,H,preU) async(2)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 2, N
        do ifp = 1, N

            preU(:) = preUjfp(:, ifp, jfp, kfp, ic)

            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, ifp, sp, kfp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(jfp, sp)
            end do
            if (vismode == 1) Qvfj(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
            call ssgetIfluxvectors(preU, Qf, F, G, H)
            G2(1:numv, ifp, jfp, kfp, ic) = F(1:numv)*S2(2, 1, ifp, jfp, kfp, ic) &
                                            + G(1:numv)*S2(2, 2, ifp, jfp, kfp, ic) &
                                            + H(1:numv)*S2(2, 3, ifp, jfp, kfp, ic)
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) present(Lmat,Q,S3,H3,Qvfk,preUkfp) &
    !$acc& private (Qf,Qs,F,G,H,preU) async(3)
    do ic = 1, NCELL
        do kfp = 2, N
        do jfp = 1, N
        do ifp = 1, N

            preU(:) = preUkfp(:, ifp, jfp, kfp, ic)

            Qf(1:numv) = 0.d0
            do sp = 1, N
                Qs(1:numv) = Q(1:numv, ifp, jfp, sp, ic)
                Qf(1:numv) = Qf(1:numv) + Qs(1:numv)*Lmat(kfp, sp)
            end do
            if (vismode == 1) Qvfk(1:numv, ifp, jfp, kfp, ic) = Qf(1:numv)
            call ssgetIfluxvectors(preU, Qf, F, G, H)
            H3(1:numv, ifp, jfp, kfp, ic) = F(1:numv)*S3(3, 1, ifp, jfp, kfp, ic) &
                                            + G(1:numv)*S3(3, 2, ifp, jfp, kfp, ic) &
                                            + H(1:numv)*S3(3, 3, ifp, jfp, kfp, ic)
        end do
        end do
        end do
    end do
    !$acc wait

    call ssinterfaceflux

    call ssprocintflux

    call ssBCflux

END SUBROUTINE sscompflux

SUBROUTINE ssinterfaceflux

    use setup3d
    IMPLICIT NONE
    INCLUDE 'mpif.h'

    integer :: faml, famr, icleft, icright, iface
    integer :: ifpl, jfpl, ifpr, jfpr, ic, sp, ifinter, sign_l, sign_r
    integer :: kfpl, kfpr, nfp, mfp

    double precision, dimension(numv)  :: Qs, Qfl, Qfr, Fnl, Fnr
    double precision, dimension(3)  :: preUl, preUr
    double precision, dimension(3)  :: normf
    double precision                :: eigv

    !$acc routine (ssgetrusanovflux) seq

    ! calculate the interface fluxes at all interior faces

    !$acc  parallel loop collapse(3) present(IBFINTER,IF2C,S1,S2,S3,Q) &
    !$acc& present(F1,G2,H3,Lmat,Gfp2Lfp) private(Qs,Qfl,Qfr,Fnl,Fnr,normf,preUl,preUr)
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

            sign_l = 1
            Qfl(1:numv) = 0.0d0
            preUl(:) = 0d0

            if (faml == 1) then

                preUl(:) = preUifp(:, ifpl, jfpl, kfpl, icleft)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(ifpl, sp)
                end do
                if (ifpl == 1) sign_l = -1
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)

            else if (faml == 2) then

                preUl(:) = preUjfp(:, ifpl, jfpl, kfpl, icleft)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(jfpl, sp)
                end do
                if (jfpl == 1) sign_l = -1
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)

            else

                preUl(:) = preUkfp(:, ifpl, jfpl, kfpl, icleft)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(kfpl, sp)
                end do
                if (kfpl == 1) sign_l = -1
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)

            end if

            ! lets get the right solution vector at flux point
            ifpr = Gfp2Lfp(8, mfp, nfp, iface)
            jfpr = Gfp2Lfp(9, mfp, nfp, iface)
            kfpr = Gfp2Lfp(10, mfp, nfp, iface)
            ic = icright

            sign_r = 1
            Qfr(1:numv) = 0.0d0
            preUr(:) = 0d0

            if (famr == 1) then
                
                preUr(:) = preUifp(:, ifpr, jfpr, kfpr, icright)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpr, kfpr, ic)
                    Qfr(1:numv) = Qfr(1:numv) + Qs(1:numv)*Lmat(ifpr, sp)
                end do
                if (ifpr == N + 1) sign_r = -1
                
            else if (famr == 2) then
                
                preUr(:) = preUjfp(:, ifpr, jfpr, kfpr, icright)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpr, sp, kfpr, ic)
                    Qfr(1:numv) = Qfr(1:numv) + Qs(1:numv)*Lmat(jfpr, sp)
                end do
                if (jfpr == N + 1) sign_r = -1
                
            else
                
                preUr(:) = preUkfp(:, ifpr, jfpr, kfpr, icright)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpr, jfpr, sp, ic)
                    Qfr(1:numv) = Qfr(1:numv) + Qs(1:numv)*Lmat(kfpr, sp)
                end do
                if (kfpr == N + 1) sign_r = -1
                
            end if

! *********************************************

            CALL ssgetrusanovflux(preUl, preUr, Qfl, Qfr, Fnl, Fnr, normf, sign_l, sign_r)

            if (faml == 1) then
                F1(1:numv, ifpl, jfpl, kfpl, icleft) = Fnl(1:numv)
            else if (faml == 2) then
                G2(1:numv, ifpl, jfpl, kfpl, icleft) = Fnl(1:numv)
            else
                H3(1:numv, ifpl, jfpl, kfpl, icleft) = Fnl(1:numv)
            end if

            if (famr == 1) then
                F1(1:numv, ifpr, jfpr, kfpr, icright) = Fnr(1:numv)
            else if (famr == 2) then
                G2(1:numv, ifpr, jfpr, kfpr, icright) = Fnr(1:numv)
            else
                H3(1:numv, ifpr, jfpr, kfpr, icright) = Fnr(1:numv)
            end if

        end do  ! do loop over points on interface
        end do  ! do loop over points on interface
    end do  ! do loop over interior faces

END SUBROUTINE ssinterfaceflux

SUBROUTINE ssPROCINTFLUX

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

    !$acc routine(ssgetrusanovflux) seq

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
    !$acc& present(F1,G2,H3) private(normf,Fnl,Fnr,Qfl,Qfr,preUl,preUr)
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

            CALL ssgetrusanovflux(preUl, preUr, Qfl, Qfr, Fnl, Fnr, normf, sign_l, sign_r)

            if (faml == 1) then
                F1(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else if (faml == 2) then
                G2(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else
                H3(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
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

END SUBROUTINE ssPROCINTFLUX

SUBROUTINE ssBCflux
    use setup3d
    IMPLICIT NONE
    INCLUDE 'mpif.h'
    integer :: faml, mfp, kfpl
    integer :: nfp, ifpl, jfpl, ic, iface, sp, ifn, sign_l, sign_r
    double precision, dimension(numv) :: Qs, Qfl, Qfr, Fnl, Fnr, eigv
    double precision :: normf(3), VN, magnorm
    double precision :: Bx, By, Bz, Bn, preUl(3), preUr(3), nx, ny, nz

    !$acc routine (ssgetrusanovflux) seq

    sign_r = 1

    ! ********************************************************
    ! Wall Faces, now INLET BC with constat Temp flux
    ! ********************************************************

    !$acc  parallel loop collapse(3) async(1) present(IBFINL,IF2C,Lmat,Gfp2Lfp,F1,G2,H3) &
    !$acc& present(S1,S2,S3,Q) &
    !$acc& private(Qs,Qfl,Qfr,Fnl,normf,preUl,preUr) &
    !$acc& private(faml,ifpl,jfpl,kfpl,sign_l,magnorm)
    DO ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            sign_l = 1
            Qfl(1:numv) = 0d0
            if (faml == 1) then

                preUl(:) = preUifp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(ifpl, sp)
                end do
                if (ifpl == 1) sign_l = -1
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then

                preUl(:) = preUjfp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(jfpl, sp)
                end do
                if (jfpl == 1) sign_l = -1
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)
            else

                preUl(:) = preUkfp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(kfpl, sp)
                end do
                if (kfpl == 1) sign_l = -1
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)
            end if

            preUr(:) = preUl(:)

            magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

            nx = normf(1)*sign_l/magnorm
            ny = normf(2)*sign_l/magnorm
            nz = normf(3)*sign_l/magnorm

            Bx = Qfl(1)
            By = Qfl(2)
            Bz = Qfl(3)
            
            Bn = Bx*nx + By*ny + Bz*nz
            
            Bx = Bn*nx
            By = Bn*ny
            Bz = Bn*nz

            Qfr(1) = Qfl(1) - 2d0*Bx
            Qfr(2) = Qfl(2) - 2d0*By
            Qfr(3) = Qfl(3) - 2d0*Bz
            Qfr(4) = Qfl(4)

            call ssgetrusanovflux(preUl,preUr,Qfl,Qfr,Fnl,Fnr,normf,sign_l,sign_r)

            if (faml == 1) then
                F1(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else if (faml == 2) then
                G2(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else
                H3(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            end if
        end do
        end do
    END DO  !

    ! ********************************************************
    ! Wall Faces, now outlET BC with constat entropy flux
    ! ********************************************************

    !$acc parallel loop collapse(3) async(2) present(IBFOUT,IF2C,Lmat,Gfp2Lfp,F1,G2,H3) &
    !$acc& present(S1,S2,S3,Q) &
    !$acc& private(Qs,Qfl,Qfr,Fnl,normf,preUl,preUr) &
    !$acc& private(faml,ifpl,jfpl,kfpl,sign_l,magnorm)
    DO ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N

            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)

            faml = Gfp2Lfp(3, mfp, nfp, iface)

            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)

            sign_l = 1
            Qfl(1:numv) = 0d0
            if (faml == 1) then

                preUl(:) = preUifp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, sp, jfpl, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(ifpl, sp)
                end do
                if (ifpl == 1) sign_l = -1
                normf(1:3) = S1(1, 1:3, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then

                preUl(:) = preUjfp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, sp, kfpl, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(jfpl, sp)
                end do
                if (jfpl == 1) sign_l = -1
                normf(1:3) = S2(2, 1:3, ifpl, jfpl, kfpl, ic)
            else

                preUl(:) = preUkfp(:, ifpl, jfpl, kfpl, ic)

                do sp = 1, N
                    Qs(1:numv) = Q(1:numv, ifpl, jfpl, sp, ic)
                    Qfl(1:numv) = Qfl(1:numv) + Qs(1:numv)*Lmat(kfpl, sp)
                end do
                if (kfpl == 1) sign_l = -1
                normf(1:3) = S3(3, 1:3, ifpl, jfpl, kfpl, ic)
            end if

            preUr(:) = preUl(:)

            magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

            nx = normf(1)*sign_l/magnorm
            ny = normf(2)*sign_l/magnorm
            nz = normf(3)*sign_l/magnorm

            Bx = Qfl(1)
            By = Qfl(2)
            Bz = Qfl(3)
            
            Bn = Bx*nx + By*ny + Bz*nz
            
            Bx = Bn*nx
            By = Bn*ny
            Bz = Bn*nz

            Qfr(1) = 2d0*Bx - Qfl(1)
            Qfr(2) = 2d0*By - Qfl(2)
            Qfr(3) = 2d0*Bz - Qfl(3)
            Qfr(4) = -Qfl(4)

            call ssgetrusanovflux(preUl,preUr,Qfl,Qfr,Fnl,Fnr,normf,sign_l,sign_r)

            if (faml == 1) then
                F1(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else if (faml == 2) then
                G2(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            else
                H3(1:numv, ifpl, jfpl, kfpl, ic) = Fnl(1:numv)
            end if
        end do
        end do
    END DO

    !$acc wait

END SUBROUTINE ssBCflux

SUBROUTINE ssgetrusanovflux(preUl, preUr, Qfl, Qfr, Fnl, Fnr, normf, sign_l, sign_r)

    use setup3d
    IMPLICIT NONE
    !$acc routine seq

    integer, intent(in) :: sign_l, sign_r
    double precision, intent(in) :: preUl(3), preUr(3), Qfl(numv), Qfr(numv), normf(3)
    double precision, intent(out):: Fnl(numv), Fnr(numv)
    double precision :: ul, vl, wl, ur, vr, wr, Vn_l, Vn_r, &
        Bxl, Byl, Bzl, Bxr, Byr, Bzr, Bx, By, Bz, psil, psir, Bn_l, Bn_r, c_h, eigv
    double precision :: magnorm, unit_x, unit_y, unit_z

    Fnl(:) = 0d0; Fnr(:) = 0d0

!   get the magnitude of normal vector |J| div(\xi) or |J| div(\eta) from left cell
    magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)

!   unit normal vector pointing from left cell to right cell
    unit_x = normf(1)/magnorm*sign_l
    unit_y = normf(2)/magnorm*sign_l
    unit_z = normf(3)/magnorm*sign_l

!   compute the Rusanov flux on physical domain along vector (unit_x,unit_y,unit_z)
    !for the left side
    ul = preUl(1)
    vl = preUl(2)
    wl = preUl(3)
    Bxl = Qfl(1)
    Byl = Qfl(2)
    Bzl = Qfl(3)
    psil = Qfl(4)

    Vn_l = ul*unit_x + vl*unit_y + wl*unit_z
    Bn_l = Bxl*unit_x + Byl*unit_y + Bzl*unit_z

    !for the right side
    ur = preUr(1)
    vr = preUr(2)
    wr = preUr(3)
    Bxr = Qfr(1)
    Byr = Qfr(2)
    Bzr = Qfr(3)
    psir = Qfr(4)

    Vn_r = ur*unit_x + vr*unit_y + wr*unit_z
    Bn_r = Bxr*unit_x + Byr*unit_y + Bzr*unit_z

    ! c_h = wspd + wspd*0.5d0*(sqrt(ul**2 + vl**2 + wl**2)+sqrt(ur**2 + vr**2 + wr**2)) - 0.5d0*(sqrt(ul**2 + vl**2 + wl**2)+sqrt(ur**2 + vr**2 + wr**2))
    c_h = wspd*umax_g
    ! c_h = wspd + 0.5d0*(sqrt(ul**2 + vl**2 + wl**2)+sqrt(ur**2 + vr**2 + wr**2))

!!!! divergence cleaning

    Fnl(1) = c_h*psil*unit_x
    Fnr(1) = c_h*psir*unit_x

    Fnl(2) = c_h*psil*unit_y
    Fnr(2) = c_h*psir*unit_y

    Fnl(3) = c_h*psil*unit_z
    Fnr(3) = c_h*psir*unit_z

    Fnl(4) = c_h*Bn_l
    Fnr(4) = c_h*Bn_r

    if (eqntype .eq. 2) then
        Fnl(4) = Fnl(4) + psil*Vn_l
        Fnr(4) = Fnr(4) + psir*Vn_r
    end if

    eigv = 0.5d0*dabs(Vn_l + Vn_r)! + c_h

!   Rusanov flux for left cell on physical domain
    Fnl = 0.5d0*(Fnl + Fnr - eigv*(Qfr - Qfl))

!   Transfer to computational domain for left cell
    Fnl(1:numv) = magnorm*sign_l*Fnl(1:numv)

!  Transfer to computational domain for right cell
    Fnr(1:numv) = sign_l*sign_r*Fnl(1:numv)

END SUBROUTINE ssgetrusanovflux

SUBROUTINE ssgetIfluxvectors(preU, Qi, Fi, Gi, Hi)

    use setup3d, only: numv, wspd, eqntype, umax_g
    IMPLICIT NONE

    !$acc routine seq

    double precision, intent(in) ::  Qi(numv), preU(3)
    double precision, intent(out)::  Fi(numv), Gi(numv), Hi(numv)
    double precision :: Bx, By, Bz, psi
    double precision :: u, v, w, c_h

    Fi(:) = 0d0; Gi(:) = 0d0; Hi(:) = 0d0

    Bx = Qi(1)
    By = Qi(2)
    Bz = Qi(3)

    u = preU(1)
    v = preU(2)
    w = preU(3)

    psi = Qi(4)

    ! c_h = wspd + wspd*sqrt(u**2 + v**2 + w**2) - sqrt(u**2 + v**2 + w**2)
    c_h = wspd*umax_g
    ! c_h = wspd + sqrt(u**2 + v**2 + w**2)

    ! divergence cleaning
    Fi(1) = c_h*psi
    Gi(2) = c_h*psi
    Hi(3) = c_h*psi

    Fi(4) = c_h*Bx
    Gi(4) = c_h*By
    Hi(4) = c_h*Bz

    if (eqntype .eq. 2) then
        Fi(4) = Fi(4) + psi*u
        Gi(4) = Gi(4) + psi*v
        Hi(4) = Hi(4) + psi*w
    end if

END SUBROUTINE ssgetIfluxvectors

subroutine ssFiveStageRk
    
    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    double precision :: rdt
    double precision :: a11, a21, a22, a23, a31, a32, a33, a41, &
        a42, a43, a51, a52, a53, a54, a55, a56

    !$acc kernels present(qj0,Q)
    qj0 = Q
    !$acc end kernels

!   stage 1
    a11 = 0.39175222700392d0
    rdt = ssdt*a11

    CALL sscompresid
    !$acc kernels present(qj0,Q,resid)
    Q = qj0 + rdt*resid
    !$acc end kernels

!   stage 2
    a21 = 0.44437049406734d0
    a22 = 0.55562950593266d0
    a23 = 0.36841059262959d0
    rdt = rdt*a22 + a23*ssdt

    CALL sscompresid
    !$acc kernels present(Q,qj0,qj2,resid)
    Q = a21*qj0 + a22*Q + a23*resid*ssdt
    qj2 = Q
    !$acc end kernels

!   stage 3
    a31 = 0.6201018513854d0
    a32 = 0.3798981486146d0
    a33 = 0.25189177424738d0
    rdt = rdt*a32 + a33*ssdt

    CALL sscompresid
    !$acc kernels present(Q,qj0,resid,qj3)
    Q = a31*qj0 + a32*Q + a33*ssdt*resid
    qj3 = Q
    !$acc end kernels

!   stage 4
    a41 = 0.17807995410773d0
    a42 = 0.82192004589227d0
    a43 = 0.54497475021237d0
    rdt = rdt*a42 + a43*ssdt

    CALL sscompresid
    !$acc kernels present(Q,qj0,resid,resid0)
    Q = a41*qj0 + a42*Q + a43*ssdt*resid
    resid0 = resid
    !$acc end kernels

!   stage 5
    a51 = 0.00683325884039d0
    a52 = 0.51723167208978d0
    a53 = 0.12759831133288d0
    a54 = 0.34833675773694d0
    a55 = 0.08460416338212d0
    a56 = 0.22600748319395d0

    CALL sscompresid
    !$acc kernels present(Q,qj0,qj2,qj3,resid0,resid)
    Q = a51*qj0 + a52*qj2 + a53*qj3 + a54*Q + a55*ssdt*resid0 + a56*ssdt*resid
    !$acc end kernels

    return
end subroutine ssFiveStageRk

! ---------------------------------------------------------------
SUBROUTINE ssFourStageRk

    use setup3d
    IMPLICIT NONE
    include 'mpif.h'

    integer:: mst
    double precision:: ak

    do mst = 1, 4
        ak = 1.d0/FLOAT(5 - mst)

        CALL sscompresid
        !$acc kernels present(Q,resid)
        Q = Q + ak*2d0*sqrt(2.d0)*ssdt*resid
        !$acc end kernels
    end do
    ctime = ctime + dt

END SUBROUTINE ssFourStageRk

subroutine ssRK_S6P3

    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: dt1, dt2, dt3, dt4, dt5
    double precision, parameter :: a40 = 0.476769811285196d0
    double precision, parameter :: a41 = 0.098511733286064d0
    double precision, parameter :: a43 = 0.424718455428740d0
    double precision, parameter :: a62 = 0.155221702560091d0
    double precision, parameter :: a65 = 0.844778297439909d0
    double precision, parameter :: b10 = 0.284220721334261d0
    double precision, parameter :: b21 = 0.284220721334261d0
    double precision, parameter :: b32 = 0.284220721334261d0
    double precision, parameter :: b43 = 0.120713785765930d0
    double precision, parameter :: b54 = 0.284220721334261d0
    double precision, parameter :: b65 = 0.240103497065900d0

    !$acc kernels present(Q,Qk0)
    Qk0 = Q
    !$acc end kernels

    !stage 1
    dt1 = b10*ssdt

    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b10*ssdt*resid
    !$acc end kernels

    !$acc kernels present(Q,Qka)
    Qka = Q
    !$acc end kernels

    !stage 2
    dt2 = dt1 + b21*ssdt

    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b21*ssdt*resid
    !$acc end kernels

    !$acc kernels present(Q,Qkb)
    Qkb = Q
    !$acc end kernels

    !stage 3
    dt3 = dt2 + b32*ssdt

    CALL sscompresid
    !$acc kernels present(Q,Qk0,resid)
    Q = Q + b32*ssdt*resid
    !$acc end kernels

    !stage 4
    dt4 = a43*dt3 + b43*dt

    CALL sscompresid
    !$acc kernels present(Q,Qk0,Qka,resid)
    Q = a40*Qk0 + a41*Qka + a43*Q + b43*ssdt*resid
    !$acc end kernels

    !stage 5
    dt5 = dt4 + b54*ssdt

    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b54*ssdt*resid
    !$acc end kernels

    !stage 6
    CALL sscompresid
    !$acc kernels present(Q,Qkb,resid)
    Q = a62*Qkb + a65*Q + b65*ssdt*resid
    !$acc end kernels

end subroutine ssRK_S6P3

subroutine ssRK_S5P3

    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: dt1, dt2, dt3, dt4
    double precision, parameter :: a30 = 0.355909775063327d0
    double precision, parameter :: a32 = 0.644090224936674d0
    double precision, parameter :: a40 = 0.367933791638137d0
    double precision, parameter :: a43 = 0.632066208361863d0
    double precision, parameter :: a52 = 0.237593836598569d0
    double precision, parameter :: a54 = 0.762406163401431d0
    double precision, parameter :: b10 = 0.377268915331368d0
    double precision, parameter :: b21 = 0.377268915331368d0
    double precision, parameter :: b32 = 0.242995220537396d0
    double precision, parameter :: b43 = 0.238458932846290d0
    double precision, parameter :: b54 = 0.287632146308408d0

    !$acc kernels present(Q,Qk0)
    Qk0 = Q
    !$acc end kernels

    !stage 1
    dt1 = b10*ssdt

    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b10*ssdt*resid
    !$acc end kernels

    !stage 2
    dt2 = dt1 + b21*ssdt

    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b21*ssdt*resid
    !$acc end kernels

    !$acc kernels present(Q,Qka)
    Qka = Q
    !$acc end kernels

    !stage 3
    dt3 = a32*dt2 + b32*ssdt

    CALL sscompresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a30*Qk0 + a32*Q + b32*ssdt*resid
    !$acc end kernels

    !stage 4
    dt4 = a43*dt3 + b43*ssdt

    CALL sscompresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a40*Qk0 + a43*Q + b43*ssdt*resid
    !$acc end kernels

    !stage 5
    CALL sscompresid
    !$acc kernels present(Q,Qka,resid)
    Q = a52*Qka + a54*Q + b54*ssdt*resid
    !$acc end kernels

end subroutine ssRK_S5P3

subroutine ssRK_S4P3

    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: dt1, dt2, dt3
    double precision, parameter :: a30 = 0.666666666666667d0
    double precision, parameter :: a32 = 0.333333333333333d0
    double precision, parameter :: b10 = 0.5d0
    double precision, parameter :: b21 = 0.5d0
    double precision, parameter :: b32 = 0.166666666666667d0
    double precision, parameter :: b43 = 0.5d0

    !$acc kernels present(Q,Qk0)
    Qk0 = Q
    !$acc end kernels

    !stage 1
    dt1 = b10*ssdt

    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b10*ssdt*resid
    !$acc end kernels

    !stage 2
    dt2 = dt1 + b21*ssdt

    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b21*ssdt*resid
    !$acc end kernels

    !stage 3
    dt3 = a32*dt2 + b32*ssdt

    CALL sscompresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a30*Qk0 + a32*Q + b32*ssdt*resid
    !$acc end kernels

    !stage 4
    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b43*ssdt*resid
    !$acc end kernels

end subroutine ssRK_S4P3

subroutine ssRK_S3P3

    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: dt1, dt2
    double precision, parameter :: a20 = 0.75d0
    double precision, parameter :: a21 = 0.25d0
    double precision, parameter :: a30 = 0.333333333333333d0
    double precision, parameter :: a32 = 0.666666666666667d0
    double precision, parameter :: b10 = 1d0
    double precision, parameter :: b21 = 0.25d0
    double precision, parameter :: b32 = 0.666666666666666d0

    !$acc kernels present(Q,Qk0)
    Qk0 = Q
    !$acc end kernels

    !stage 1
    dt1 = b10*ssdt

    CALL sscompresid
    !$acc kernels present(Q,resid)
    Q = Q + b10*ssdt*resid
    !$acc end kernels

    !stage 2
    dt2 = a21*dt1 + b21*ssdt

    CALL sscompresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a20*Qk0 + a21*Q + b21*ssdt*resid
    !$acc end kernels

    !stage 3
    CALL sscompresid
    !$acc kernels present(Q,Qk0,resid)
    Q = a30*Qk0 + a32*Q + b32*ssdt*resid
    !$acc end kernels

end subroutine ssRK_S3P3
