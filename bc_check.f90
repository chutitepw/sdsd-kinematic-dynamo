! =====================================================================
!  Boundary-condition monitor (works for the SD-BR1 and FR-BR2 schemes)
!
!  The boundary conditions are imposed weakly through the ghost states,
!  so the interior solution extrapolated to the boundary satisfies them
!  only up to the discretisation error.  This routine measures that
!  error at every report interval and writes it to bcCheck.out:
!
!    base (perfect conductor): rms(B_r) / rms(|B|)         -> 0
!    top  (radial field)     : rms(|B_t|) / rms(|B|)       -> 0
!    top                     : rms(psi)  (psi = 0 imposed) compared with
!                              the volume rms of psi
! =====================================================================
subroutine bc_report
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: ifn, nfp, mfp, iface, ic, faml, ifpl, jfpl, kfpl, sp, is, js, ks
    double precision :: Qf(numv), normf(3), magnorm, Bn, B2, a(9), ag(9)
    double precision :: sbn, sb2, stt, st2, sps, spv, spb
    logical, save :: first = .true.

    sbn = 0d0; sb2 = 0d0; spb = 0d0
    !$acc  parallel loop collapse(3) present(IBFINL,IF2C,Gfp2Lfp,Lmat,Q,S1,S2,S3) &
    !$acc& private(Qf,normf) reduction(+:sbn,sb2,spb)
    do ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N
            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)
            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)
            Qf(:) = 0d0
            do sp = 1, N
                if (faml == 1) then
                    Qf(:) = Qf(:) + Lmat(ifpl, sp)*Q(:, sp, jfpl, kfpl, ic)
                else if (faml == 2) then
                    Qf(:) = Qf(:) + Lmat(jfpl, sp)*Q(:, ifpl, sp, kfpl, ic)
                else
                    Qf(:) = Qf(:) + Lmat(kfpl, sp)*Q(:, ifpl, jfpl, sp, ic)
                end if
            end do
            if (faml == 1) then
                normf(:) = S1(1, :, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                normf(:) = S2(2, :, ifpl, jfpl, kfpl, ic)
            else
                normf(:) = S3(3, :, ifpl, jfpl, kfpl, ic)
            end if
            magnorm = sqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)
            Bn = (Qf(1)*normf(1) + Qf(2)*normf(2) + Qf(3)*normf(3))/magnorm
            B2 = Qf(1)**2 + Qf(2)**2 + Qf(3)**2
            sbn = sbn + Bn**2
            sb2 = sb2 + B2
            spb = spb + Qf(4)**2
        end do
        end do
    end do

    stt = 0d0; st2 = 0d0; sps = 0d0
    !$acc  parallel loop collapse(3) present(IBFOUT,IF2C,Gfp2Lfp,Lmat,Q,S1,S2,S3) &
    !$acc& private(Qf,normf) reduction(+:stt,st2,sps)
    do ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N
            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)
            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)
            Qf(:) = 0d0
            do sp = 1, N
                if (faml == 1) then
                    Qf(:) = Qf(:) + Lmat(ifpl, sp)*Q(:, sp, jfpl, kfpl, ic)
                else if (faml == 2) then
                    Qf(:) = Qf(:) + Lmat(jfpl, sp)*Q(:, ifpl, sp, kfpl, ic)
                else
                    Qf(:) = Qf(:) + Lmat(kfpl, sp)*Q(:, ifpl, jfpl, sp, ic)
                end if
            end do
            if (faml == 1) then
                normf(:) = S1(1, :, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                normf(:) = S2(2, :, ifpl, jfpl, kfpl, ic)
            else
                normf(:) = S3(3, :, ifpl, jfpl, kfpl, ic)
            end if
            magnorm = sqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)
            Bn = (Qf(1)*normf(1) + Qf(2)*normf(2) + Qf(3)*normf(3))/magnorm
            B2 = Qf(1)**2 + Qf(2)**2 + Qf(3)**2
            stt = stt + (B2 - Bn**2)
            st2 = st2 + B2
            sps = sps + Qf(4)**2
        end do
        end do
    end do

    spv = 0d0
    !$acc parallel loop collapse(4) present(Q) reduction(+:spv)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        spv = spv + Q(4, is, js, ks, ic)**2
    end do
    end do
    end do
    end do

    a(1) = sbn; a(2) = sb2; a(3) = stt; a(4) = st2; a(5) = sps; a(6) = spv; a(7) = spb
    a(8) = dble(NINLET)*N*N; a(9) = dble(NOUTLET)*N*N
    call MPI_ALLREDUCE(a, ag, 9, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)

    if (rank .eq. 0) then
        if (first) then
            open (23, file='bcCheck.out', status='unknown')
            write (23, '(a)') 'ITER    Day    base:rms(Br)/rms(B)    top:rms(Bt)/rms(B)    top:rms(psi)    base:rms(psi)    volume:rms(psi)'
            close (23)
            first = .false.
        end if
        open (23, file='bcCheck.out', position='append')
        write (23, '(i8,6(4X,G0.10))') iter, currentDay, sqrt(ag(1)/max(ag(2), tiny(1d0))), &
            sqrt(ag(3)/max(ag(4), tiny(1d0))), sqrt(ag(5)/max(ag(9), 1d0)), &
            sqrt(ag(7)/max(ag(8), 1d0)), sqrt(ag(6)/(dble(NCELLGLOB)*N*N*N))
        close (23)
    end if

end subroutine bc_report
