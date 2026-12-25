! =====================================================================
!  Flux Reconstruction (g_DG correction functions) + Bassi-Rebay II
!  set-up for the CHORUS SDSD kinematic dynamo code.
!
!  Reference element [0,1]^3, N Gauss-Legendre solution points (SPs)
!  per direction.  The N x N face points of each face are the points
!  where the SP lines meet the face, i.e. exactly the boundary flux
!  points (index 1 and N+1) of the spectral difference arrays, so the
!  face maps Gfp2Lfp / map1, the face metrics S1/S2/S3 and the face
!  velocities / resistivities of the SD code are reused unchanged.
!
!  Local face numbering (same as IF2C(:,3)):
!     1: k = 0    2: k = 1    3: j = 0    4: j = 1    5: i = 0    6: i = 1
!  A face point is addressed by its two tangential SP indices (a,b):
!     faces 5,6 -> (j,k)     faces 3,4 -> (i,k)     faces 1,2 -> (i,j)
! =====================================================================

subroutine fr_gauss_legendre(np, x, w)
    ! nodes and weights of the np-point Gauss-Legendre rule on [0,1]
    implicit none
    integer, intent(in) :: np
    double precision, intent(out) :: x(np), w(np)
    double precision, parameter :: pi = 3.141592653589793238d0
    double precision :: z, p0, p1, p2, dp, dz
    integer :: i, k, it

    do i = 1, np
        z = -cos(pi*(dble(i) - 0.25d0)/(dble(np) + 0.5d0))
        do it = 1, 100
            p0 = 1d0
            p1 = z
            do k = 2, np
                p2 = (dble(2*k - 1)*z*p1 - dble(k - 1)*p0)/dble(k)
                p0 = p1
                p1 = p2
            end do
            if (np == 1) p0 = 1d0
            dp = dble(np)*(z*p1 - p0)/(z*z - 1d0)
            dz = p1/dp
            z = z - dz
            if (abs(dz) < 1d-15) exit
        end do
        p0 = 1d0
        p1 = z
        do k = 2, np
            p2 = (dble(2*k - 1)*z*p1 - dble(k - 1)*p0)/dble(k)
            p0 = p1
            p1 = p2
        end do
        dp = dble(np)*(z*p1 - p0)/(z*z - 1d0)
        x(i) = 0.5d0*(1d0 + z)
        w(i) = 1d0/((1d0 - z*z)*dp*dp)      ! = 2/((1-z^2) P_n'(z)^2) / 2
    end do

end subroutine fr_gauss_legendre

subroutine fr_legendre(n, z, p, dp)
    ! Legendre polynomial P_n(z) and its derivative on [-1,1]
    implicit none
    integer, intent(in) :: n
    double precision, intent(in) :: z
    double precision, intent(out) :: p, dp
    double precision :: p0, p1, p2, d0, d1, d2
    integer :: k

    if (n == 0) then
        p = 1d0; dp = 0d0
        return
    end if
    p0 = 1d0; d0 = 0d0
    p1 = z; d1 = 1d0
    do k = 2, n
        p2 = (dble(2*k - 1)*z*p1 - dble(k - 1)*p0)/dble(k)
        d2 = d0 + dble(2*k - 1)*p1
        p0 = p1; p1 = p2
        d0 = d1; d1 = d2
    end do
    p = p1; dp = d1

end subroutine fr_legendre

subroutine fr_operators
    ! 1D operators: differentiation matrix, boundary extrapolation and
    ! the derivatives of the g_DG (Radau) correction functions at the SPs
    use setup3d
    implicit none
    integer :: i, r, s, k
    double precision :: num, den, summ, z, pn, dpn, pm, dpm, hhval

    allocate (frD(N, N), frL0(N), frL1(N), frgL(N), frgR(N))

    ! frD(i,r) = h_r'(xi_i)
    do r = 1, N
        den = 1d0
        do s = 1, N
            if (s /= r) den = den*(Xs(r) - Xs(s))
        end do
        do i = 1, N
            summ = 0d0
            do k = 1, N
                if (k == r) cycle
                num = 1d0
                do s = 1, N
                    if (s /= r .and. s /= k) num = num*(Xs(i) - Xs(s))
                end do
                summ = summ + num
            end do
            frD(i, r) = summ/den
        end do
    end do

    do r = 1, N
        frL0(r) = hhval(r, 0d0)
        frL1(r) = hhval(r, 1d0)
    end do

    ! g_L = (-1)^N/2 (P_N - P_{N-1}),  g_R = 1/2 (P_N + P_{N-1})  on [0,1]
    do i = 1, N
        z = 2d0*Xs(i) - 1d0
        call fr_legendre(N, z, pn, dpn)
        call fr_legendre(N - 1, z, pm, dpm)
        frgL(i) = dble((-1)**N)*(dpn - dpm)      ! d/dxi = 2 d/dz
        frgR(i) = (dpn + dpm)
    end do

    !$acc enter data copyin(frD, frL0, frL1, frgL, frgR, frw)

end subroutine fr_operators

subroutine fr_face_addr(fam, ifp, jfp, kfp, np, f, a, b)
    ! (family, flux-point indices) of the SD face maps -> (face, a, b)
    implicit none
    !$acc routine seq
    integer, intent(in) :: fam, ifp, jfp, kfp, np
    integer, intent(out) :: f, a, b

    if (fam == 1) then
        f = 5; if (ifp /= 1) f = 6
        a = jfp; b = kfp
    else if (fam == 2) then
        f = 3; if (jfp /= 1) f = 4
        a = ifp; b = kfp
    else
        f = 1; if (kfp /= 1) f = 2
        a = ifp; b = jfp
    end if

end subroutine fr_face_addr

subroutine fr_setup
    ! allocate the FR arrays, compute the SP metrics and the static
    ! BR2 face-lifting vectors
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: ic, is, js, ks, m, f, a, b, d, x, IB, K, mfp, nfp, faml, ifpl, jfpl, kfpl
    double precision :: xi, eta, beta, xxs(3, 8), cd(3, 3), c(3), wL, wR
    double precision :: xxi, yxi, zxi, xeta, yeta, zeta, xbeta, ybeta, zbeta
    !$acc routine (Deri_transfinite) seq
    !$acc routine (fr_face_addr) seq

    call fr_operators

    allocate (frSs(3, 3, N, N, N, NCELL))
    allocate (frcl(3, N, N, 6, NCELL))
    allocate (frFc(numv, N, N, 6, NCELL), frdQ(numv, N, N, 6, NCELL))
    allocate (frFd(numv, 3, N, N, N, NCELL))
    allocate (frsb(frnvx, N, N, max(NPROCINT, 1)), frrb(frnvx, N, N, max(NPROCINT, 1)))
    allocate (frclr(3, N, N, max(NPROCINT, 1)))
    allocate (frtemp(frnvx*N*N*max(MAXCOMMINT, 1)), frRBUF(frnvx*N*N*max(MAXCOMMINT, 1), max(NPROCCOMM, 1)))
    !$acc enter data create(frSs, frcl, frFc, frdQ, frFd, frsb, frrb, frclr, frtemp, frRBUF)

    !$acc  parallel loop collapse(4) present(XV,YV,ZV,IVCELL,Xs,frSs) private(xxs,cd) &
    !$acc& private(xi,eta,beta,xxi,yxi,zxi,xeta,yeta,zeta,xbeta,ybeta,zbeta)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            xxs(1, :) = XV(IVCELL(ic, :))
            xxs(2, :) = YV(IVCELL(ic, :))
            xxs(3, :) = ZV(IVCELL(ic, :))

            xi = Xs(is)
            eta = Xs(js)
            beta = Xs(ks)

            call Deri_transfinite(xxs, xi, eta, beta, cd)

            xxi = cd(1, 1); yxi = cd(2, 1); zxi = cd(3, 1)
            xeta = cd(1, 2); yeta = cd(2, 2); zeta = cd(3, 2)
            xbeta = cd(1, 3); ybeta = cd(2, 3); zbeta = cd(3, 3)

            frSs(1, 1, is, js, ks, ic) = yeta*zbeta - ybeta*zeta
            frSs(1, 2, is, js, ks, ic) = xbeta*zeta - xeta*zbeta
            frSs(1, 3, is, js, ks, ic) = xeta*ybeta - xbeta*yeta

            frSs(2, 1, is, js, ks, ic) = ybeta*zxi - yxi*zbeta
            frSs(2, 2, is, js, ks, ic) = xxi*zbeta - xbeta*zxi
            frSs(2, 3, is, js, ks, ic) = xbeta*yxi - xxi*ybeta

            frSs(3, 1, is, js, ks, ic) = yxi*zeta - yeta*zxi
            frSs(3, 2, is, js, ks, ic) = xeta*zxi - xxi*zeta
            frSs(3, 3, is, js, ks, ic) = xxi*yeta - xeta*yxi

        end do
        end do
        end do
    end do

    ! BR2 lifting of a unit jump on face f, extrapolated back to the
    ! face point:  c_f = sum_m h_m(face) g'(xi_m) S_d(m)/|J_m|
    ! so that  r_f|_face = c_f (x) (Qcom - Qown)
    !$acc parallel loop collapse(4) present(frcl,frSs,Jac,frL0,frL1,frgL,frgR) private(c)
    do ic = 1, NCELL
        do f = 1, 6
        do b = 1, N
        do a = 1, N
            c(:) = 0d0
            do m = 1, N
                if (f == 5) then
                    c(:) = c(:) + frL0(m)*frgL(m)*frSs(1, :, m, a, b, ic)/Jac(m, a, b, ic)
                else if (f == 6) then
                    c(:) = c(:) + frL1(m)*frgR(m)*frSs(1, :, m, a, b, ic)/Jac(m, a, b, ic)
                else if (f == 3) then
                    c(:) = c(:) + frL0(m)*frgL(m)*frSs(2, :, a, m, b, ic)/Jac(a, m, b, ic)
                else if (f == 4) then
                    c(:) = c(:) + frL1(m)*frgR(m)*frSs(2, :, a, m, b, ic)/Jac(a, m, b, ic)
                else if (f == 1) then
                    c(:) = c(:) + frL0(m)*frgL(m)*frSs(3, :, a, b, m, ic)/Jac(a, b, m, ic)
                else
                    c(:) = c(:) + frL1(m)*frgR(m)*frSs(3, :, a, b, m, ic)/Jac(a, b, m, ic)
                end if
            end do
            frcl(:, a, b, f, ic) = c(:)
        end do
        end do
        end do
    end do

    ! lifting vectors of the remote cells on processor interfaces (static)
    if (NPROCINT > 0) then
        !$acc parallel loop collapse(3) present(frsb,frcl,IBFPROC,IF2C,Gfp2Lfp)
        do IB = 1, NPROCINT
            do nfp = 1, N
            do mfp = 1, N
                K = IBFPROC(IB)
                ic = IF2C(K, 1)
                faml = Gfp2Lfp(3, mfp, nfp, K)
                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)
                call fr_face_addr(faml, ifpl, jfpl, kfpl, N, f, a, b)
                frsb(1:3, mfp, nfp, IB) = frcl(1:3, a, b, f, ic)
            end do
            end do
        end do
        call fr_exchange(3)
        !$acc parallel loop collapse(3) present(frrb,frclr)
        do IB = 1, NPROCINT
            do nfp = 1, N
            do mfp = 1, N
                frclr(1:3, mfp, nfp, IB) = frrb(1:3, mfp, nfp, IB)
            end do
            end do
        end do
    end if

    if (rank .eq. 0) then
        write (*, '(a,i2,a,f6.2)') ' FR(g_DG)-BR2 scheme: N = ', N, ', BR2 penalty eta_f = ', br2_eta
    end if

end subroutine fr_setup

subroutine fr_exchange(nv)
    ! exchange frsb(1:nv,:,:,:) across the processor interfaces; the
    ! values of the neighbouring cells are returned in frrb(1:nv,:,:,:)
    ! in the LOCAL (mfp,nfp) numbering of each face.
    use setup3d
    implicit none
    include 'mpif.h'

    integer, intent(in) :: nv
    integer :: I, IB, nfp, mfp, nfprm, mfprm, M, k, ivar, bndOnProc
    integer :: TAG, DEST, SOURCE, MLENGTH
    integer :: REQHANDLE(max(NPROCCOMM, 1)), ISTAT(MPI_STATUS_SIZE, max(NPROCCOMM, 1))

    if (NPROCCOMM .le. 0) return

    MLENGTH = N*N*nv

    !$acc host_data use_device(frRBUF)
    do I = 1, NPROCCOMM
        TAG = IBFPROC(COMMWITHIB(I))
        SOURCE = COMMWITH(I)
        call MPI_IRECV(frRBUF(1, I), MLENGTH*NPROCINTPERPROC(SOURCE), MPI_DOUBLE_PRECISION, SOURCE, TAG, &
                       MPI_COMM_WORLD, REQHANDLE(I), IERROR)
    end do
    !$acc end host_data

    do I = 1, NPROCCOMM
        !$acc  parallel loop collapse(3) present(frsb,frtemp) &
        !$acc& present(NPROCINTPERPROC,COMMWITH,COMMWITHIB)
        do IB = 1, MAXPROCINT
            do nfp = 1, N
            do mfp = 1, N
                if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle
                M = (IB - 1)*N*N*nv + (nfp - 1)*N*nv + (mfp - 1)*nv
                bndOnProc = COMMWITHIB(I) - 1 + IB
                do ivar = 1, nv
                    frtemp(M + ivar) = frsb(ivar, mfp, nfp, bndOnProc)
                end do
            end do
            end do
        end do

        !$acc host_data use_device(frtemp)
        TAG = PROCINT2F_PROC(COMMWITHIB(I))
        DEST = COMMWITH(I)
        call MPI_SEND(frtemp(1), MLENGTH*NPROCINTPERPROC(DEST), MPI_DOUBLE_PRECISION, DEST, TAG, &
                      MPI_COMM_WORLD, IERROR)
        !$acc end host_data
    end do

    call MPI_WAITALL(NPROCCOMM, REQHANDLE, ISTAT, IERROR)

    !$acc  parallel loop collapse(4) present(map1,frrb,frRBUF) &
    !$acc& present(NPROCINTPERPROC,COMMWITH,COMMWITHIB)
    do I = 1, NPROCCOMM
    do IB = 1, MAXPROCINT
        do nfprm = 1, N
        do mfprm = 1, N
            if (IB .gt. NPROCINTPERPROC(COMMWITH(I))) cycle
            M = (IB - 1)*N*N*nv + (nfprm - 1)*N*nv + (mfprm - 1)*nv
            k = COMMWITHIB(I) - 1 + IB
            mfp = map1(1, mfprm, nfprm, k)
            nfp = map1(2, mfprm, nfprm, k)
            do ivar = 1, nv
                frrb(ivar, mfp, nfp, k) = frRBUF(M + ivar, I)
            end do
        end do
        end do
    end do
    end do

end subroutine fr_exchange
