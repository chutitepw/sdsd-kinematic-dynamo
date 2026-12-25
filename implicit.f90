! =====================================================================
!  Implicit time stepping for the FR(g_DG)-BR2 scheme on hexahedra
!  (after R. B. Modi et al., "Implicit Time Stepping for Higher Order
!  Flux-Reconstruction Schemes", arXiv:2612.04665)
!
!    dQ/dt = R(Q),   R = existing FR-BR2 residual (compresid)
!
!  ESDIRK stages (explicit first stage, constant diagonal gamma):
!      Q_i - gamma dt R(Q_i) = Q^n + dt sum_{j<i} a_ij K_j
!    itime = 1 : trapezoidal rule        (2 stages, gamma = 1/2, A-stable)
!    itime = 2 : ESDIRK2(1)3L[2]SA       (3 stages, gamma = 1 - sqrt(2)/2,
!                                         L-stable, stiffly accurate)
!
!  Each implicit stage is solved by a Jacobian-free Newton-Krylov
!  method: right-preconditioned restarted GMRES, the Jacobian-vector
!  product is obtained from residual evaluations only, and the
!  preconditioner is a frozen element block Jacobi (one dense
!  (numv N^3)^2 block per hexahedron, obtained by coloured residual
!  evaluations - the BR2 stencil is compact, so a distance-1 colouring
!  of the face-neighbour graph is sufficient).
!
!  The kinematic dynamo residual is linear and homogeneous in Q
!  (im_linear = 1): J v = v - gamma dt R(v) exactly and Newton converges
!  in one step up to the GMRES tolerance.  With im_linear = 0 the usual
!  finite-difference directional derivative is used instead (needed for
!  a nonlinear residual, e.g. full MHD).
! =====================================================================

double precision function im_dot(a, b)
    use setup3d
    implicit none
    include 'mpif.h'
    double precision, intent(in) :: a(numv, N, N, N, NCELL), b(numv, N, N, N, NCELL)
    double precision :: loc, glob
    integer :: ic, is, js, ks, v

    loc = 0d0
    !$acc parallel loop collapse(5) present(a,b) reduction(+:loc)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
    do v = 1, numv
        loc = loc + a(v, is, js, ks, ic)*b(v, is, js, ks, ic)
    end do
    end do
    end do
    end do
    end do
    call MPI_ALLREDUCE(loc, glob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    im_dot = glob

end function im_dot

subroutine im_lincomb(a, x, b, y, z)
    ! z = a x + b y
    use setup3d
    implicit none
    double precision, intent(in) :: a, b
    double precision, intent(in) :: x(numv, N, N, N, NCELL), y(numv, N, N, N, NCELL)
    double precision, intent(out) :: z(numv, N, N, N, NCELL)
    integer :: ic, is, js, ks, v

    !$acc parallel loop collapse(5) present(x,y,z)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
    do v = 1, numv
        z(v, is, js, ks, ic) = a*x(v, is, js, ks, ic) + b*y(v, is, js, ks, ic)
    end do
    end do
    end do
    end do
    end do

end subroutine im_lincomb

subroutine im_alloc
    use setup3d
    implicit none
    integer :: nb

    if (allocated(imQ0)) return
    nb = numv*N*N*N
    allocate (imQ0(numv, N, N, N, NCELL), imQs(numv, N, N, N, NCELL), imrhs(numv, N, N, N, NCELL))
    allocate (imdu(numv, N, N, N, NCELL), imw(numv, N, N, N, NCELL), imz(numv, N, N, N, NCELL))
    allocate (imR0(numv, N, N, N, NCELL))
    allocate (imV(numv, N, N, N, NCELL, im_krylov + 1))
    allocate (imK(numv, N, N, N, NCELL, 2))
    !$acc enter data create(imQ0, imQs, imrhs, imdu, imw, imz, imR0, imV, imK)
    if (im_precond .eq. 1) then
        allocate (imPinv(nb, nb, NCELL))
        !$acc enter data create(imPinv)
        if (rank .eq. 0) write (*, '(a,f10.1,a)') ' block-Jacobi preconditioner storage per rank ~', &
            dble(nb)*dble(nb)*dble(NCELL)*dble(kind(imPinv))/1d6, ' MB'
    end if
    if (rank .eq. 0) then
        open (22, file='implicit.out', status='unknown')
        write (22, '(a)') 'ITER    Day    stage    Newton_its    GMRES_its    resid0    resid_final'
        close (22)
    end if

end subroutine im_alloc

subroutine im_colour
    ! distance-1 colouring of the face-neighbour graph of the elements,
    ! consistent across the MPI partitions.  Cells of one colour share no
    ! face, so with the compact BR2 stencil their diagonal Jacobian
    ! blocks can be probed simultaneously.
    use setup3d
    implicit none
    include 'mpif.h'

    integer, allocatable :: nnb(:), nbl(:, :), remcol(:)
    logical, allocatable :: mark(:)
    logical :: used(64)
    integer :: ic, ir, k, i, IB, iface, c, nconf, nconfg, sweep, mfp, nfp, cmax

    allocate (imcolor(NCELL), nnb(NCELL), nbl(6, NCELL), remcol(max(NPROCINT, 1)), mark(NCELL))
    nnb = 0
    do i = 1, NINTER
        iface = IBFINTER(i)
        ic = IF2C(iface, 1); ir = IF2C(iface, 2)
        nnb(ic) = nnb(ic) + 1; nbl(nnb(ic), ic) = ir
        nnb(ir) = nnb(ir) + 1; nbl(nnb(ir), ir) = ic
    end do
    do IB = 1, NPROCINT
        ic = IF2C(IBFPROC(IB), 1)
        nnb(ic) = nnb(ic) + 1; nbl(nnb(ic), ic) = -IB
    end do

    ! local greedy colouring
    imcolor = 0
    do ic = 1, NCELL
        used = .false.
        do k = 1, nnb(ic)
            if (nbl(k, ic) > 0) then
                if (imcolor(nbl(k, ic)) > 0) used(imcolor(nbl(k, ic))) = .true.
            end if
        end do
        c = 1
        do while (used(c))
            c = c + 1
        end do
        imcolor(ic) = c
    end do

    ! resolve conflicts across processor interfaces: the cell on the
    ! higher rank is recoloured
    remcol = 0
    do sweep = 1, 10*NPROC + 10
        if (NPROCINT > 0) then
            do IB = 1, NPROCINT
                frsb(1, :, :, IB) = dble(imcolor(IF2C(IBFPROC(IB), 1)))
            end do
            !$acc update device(frsb)
            call fr_exchange(1)
            !$acc update host(frrb)
            do IB = 1, NPROCINT
                remcol(IB) = nint(frrb(1, 1, 1, IB))
            end do
        end if
        mark = .false.
        nconf = 0
        do IB = 1, NPROCINT
            ic = IF2C(IBFPROC(IB), 1)
            if (imcolor(ic) == remcol(IB)) then
                nconf = nconf + 1
                if (rank > PROCINT2PROC(IB)) mark(ic) = .true.
            end if
        end do
        call MPI_ALLREDUCE(nconf, nconfg, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, IERROR)
        if (nconfg == 0) exit
        do ic = 1, NCELL
            if (.not. mark(ic)) cycle
            used = .false.
            do k = 1, nnb(ic)
                if (nbl(k, ic) > 0) then
                    used(imcolor(nbl(k, ic))) = .true.
                else
                    used(remcol(-nbl(k, ic))) = .true.
                end if
            end do
            c = 1
            do while (used(c))
                c = c + 1
            end do
            imcolor(ic) = c
        end do
    end do
    if (nconfg .ne. 0 .and. rank .eq. 0) print *, 'WARNING: element colouring did not converge'

    cmax = maxval(imcolor)
    call MPI_ALLREDUCE(cmax, imncolor, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, IERROR)
    !$acc enter data copyin(imcolor)
    if (rank .eq. 0) write (*, '(a,i3,a)') ' element colouring for the block-Jacobi probes: ', imncolor, ' colours'

    deallocate (nnb, nbl, remcol, mark)

end subroutine im_colour

subroutine im_build_precond(gdt)
    ! element block Jacobi:  P_e = ( I - gdt dR_e/dQ_e )^-1
    ! The blocks are probed with (colours) x (numv N^3) residual
    ! evaluations; inverted with Gauss-Jordan (partial pivoting, double
    ! precision) on the host and stored in precision im_pk.
    use setup3d
    implicit none
    include 'mpif.h'

    double precision, intent(in) :: gdt
    integer :: nb, ic, is, js, ks, v, l, c, jd, jv, ji, jj, jk, i, j, k, ip
    double precision, allocatable :: A(:, :), Ai(:, :)
    double precision :: eps, t, piv, t0, t1
    double precision, parameter :: epsm = 1.11d-16

    nb = numv*N*N*N
    if (.not. allocated(imcolor)) call im_colour
    t0 = mpi_wtime()

    ! base state of the probes
    if (im_linear .eq. 1) then
        !$acc kernels present(imQs, imR0)
        imQs = 0d0
        imR0 = 0d0
        !$acc end kernels
    else
        call compresid
        !$acc kernels present(imQs, imR0, Q, resid)
        imQs = Q
        imR0 = resid
        !$acc end kernels
    end if
    !$acc kernels present(imz, Q)
    imz = Q
    !$acc end kernels

    do c = 1, imncolor
        do jd = 1, nb
            jv = mod(jd - 1, numv) + 1
            ji = mod((jd - 1)/numv, N) + 1
            jj = mod((jd - 1)/(numv*N), N) + 1
            jk = (jd - 1)/(numv*N*N) + 1

            !$acc parallel loop collapse(5) present(Q, imQs, imcolor) private(eps)
            do ic = 1, NCELL
            do ks = 1, N
            do js = 1, N
            do is = 1, N
            do v = 1, numv
                Q(v, is, js, ks, ic) = imQs(v, is, js, ks, ic)
                if (imcolor(ic) == c .and. v == jv .and. is == ji .and. js == jj .and. ks == jk) then
                    if (im_linear .eq. 1) then
                        eps = 1d0
                    else
                        eps = sqrt(epsm)*(1d0 + abs(imQs(v, is, js, ks, ic)))
                    end if
                    Q(v, is, js, ks, ic) = imQs(v, is, js, ks, ic) + eps
                end if
            end do
            end do
            end do
            end do
            end do

            call compresid

            !$acc parallel loop collapse(5) present(resid, imR0, imQs, imPinv, imcolor) private(eps, l)
            do ic = 1, NCELL
            do ks = 1, N
            do js = 1, N
            do is = 1, N
            do v = 1, numv
                if (imcolor(ic) == c) then
                    if (im_linear .eq. 1) then
                        eps = 1d0
                    else
                        eps = sqrt(epsm)*(1d0 + abs(imQs(jv, ji, jj, jk, ic)))
                    end if
                    l = v + numv*((is - 1) + N*((js - 1) + N*(ks - 1)))
                    imPinv(l, jd, ic) = real((resid(v, is, js, ks, ic) - imR0(v, is, js, ks, ic))/eps, im_pk)
                end if
            end do
            end do
            end do
            end do
            end do
        end do
    end do

    !$acc kernels present(imz, Q)
    Q = imz
    !$acc end kernels

    ! invert I - gdt A_e on the host
    !$acc update host(imPinv)
    allocate (A(nb, nb), Ai(nb, nb))
    do ic = 1, NCELL
        A(:, :) = -gdt*dble(imPinv(:, :, ic))
        Ai(:, :) = 0d0
        do i = 1, nb
            A(i, i) = A(i, i) + 1d0
            Ai(i, i) = 1d0
        end do
        do k = 1, nb
            ip = k
            piv = abs(A(k, k))
            do i = k + 1, nb
                if (abs(A(i, k)) > piv) then
                    piv = abs(A(i, k)); ip = i
                end if
            end do
            if (ip /= k) then
                do j = 1, nb
                    t = A(k, j); A(k, j) = A(ip, j); A(ip, j) = t
                    t = Ai(k, j); Ai(k, j) = Ai(ip, j); Ai(ip, j) = t
                end do
            end if
            t = 1d0/A(k, k)
            A(k, :) = A(k, :)*t
            Ai(k, :) = Ai(k, :)*t
            do i = 1, nb
                if (i == k) cycle
                t = A(i, k)
                if (t /= 0d0) then
                    A(i, :) = A(i, :) - t*A(k, :)
                    Ai(i, :) = Ai(i, :) - t*Ai(k, :)
                end if
            end do
        end do
        imPinv(:, :, ic) = real(Ai(:, :), im_pk)
    end do
    deallocate (A, Ai)
    !$acc update device(imPinv)

    im_pc_gdt = gdt
    t1 = mpi_wtime()
    if (rank .eq. 0) write (*, '(a,i6,a,f9.2,a)') ' block-Jacobi preconditioner built: ', imncolor*nb, &
        ' residual evaluations, ', t1 - t0, ' s'

end subroutine im_build_precond

subroutine im_precond_apply(x, z)
    ! z = P x  (element-local dense matrix-vector products)
    use setup3d
    implicit none
    double precision, intent(in) :: x(numv*N*N*N, NCELL)
    double precision, intent(out) :: z(numv*N*N*N, NCELL)
    integer :: ic, i, j, nb
    double precision :: s

    nb = numv*N*N*N
    if (im_precond .ne. 1) then
        !$acc parallel loop collapse(2) present(x, z)
        do ic = 1, NCELL
        do i = 1, nb
            z(i, ic) = x(i, ic)
        end do
        end do
        return
    end if

    !$acc parallel loop gang present(x, z, imPinv)
    do ic = 1, NCELL
        !$acc loop vector private(s)
        do i = 1, nb
            s = 0d0
            !$acc loop seq
            do j = 1, nb
                s = s + dble(imPinv(i, j, ic))*x(j, ic)
            end do
            z(i, ic) = s
        end do
    end do

end subroutine im_precond_apply

subroutine im_matvec(gdt, x, w, unorm)
    ! w = J x = x - gdt dR/dQ x,  around the state imQs (R(imQs) = imR0)
    use setup3d
    implicit none
    double precision, intent(in) :: gdt, unorm
    double precision, intent(in) :: x(numv, N, N, N, NCELL)
    double precision, intent(out) :: w(numv, N, N, N, NCELL)
    double precision :: eps, xn, im_dot
    double precision, parameter :: epsm = 1.11d-16
    integer :: ic, is, js, ks, v

    if (im_linear .eq. 1) then
        !$acc parallel loop collapse(5) present(Q, x)
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
        do v = 1, numv
            Q(v, is, js, ks, ic) = x(v, is, js, ks, ic)
        end do
        end do
        end do
        end do
        end do
        call compresid
        call im_lincomb(1d0, x, -gdt, resid, w)
    else
        xn = sqrt(im_dot(x, x))
        eps = sqrt((1d0 + unorm)*epsm)/max(xn, tiny(1d0))
        call im_lincomb(1d0, imQs, eps, x, Q)
        call compresid
        !$acc parallel loop collapse(5) present(w, x, resid, imR0)
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
        do v = 1, numv
            w(v, is, js, ks, ic) = x(v, is, js, ks, ic) &
                                   - gdt*(resid(v, is, js, ks, ic) - imR0(v, is, js, ks, ic))/eps
        end do
        end do
        end do
        end do
        end do
    end if

end subroutine im_matvec

subroutine im_gmres(gdt, b, x, rtol, nit, relres)
    ! right-preconditioned restarted GMRES(im_krylov) for J x = b, x0 = 0
    ! (modified Gram-Schmidt, Givens rotations)
    use setup3d
    implicit none
    double precision, intent(in) :: gdt, rtol
    double precision, intent(in) :: b(numv, N, N, N, NCELL)
    double precision, intent(out) :: x(numv, N, N, N, NCELL)
    integer, intent(out) :: nit
    double precision, intent(out) :: relres

    double precision :: H(im_krylov + 1, im_krylov), cs(im_krylov), sn(im_krylov), g(im_krylov + 1), y(im_krylov)
    double precision :: beta, beta0, t, hn, unorm, im_dot
    integer :: j, i, k, m, cyc, jl

    m = im_krylov
    nit = 0
    unorm = 0d0
    if (im_linear .ne. 1) unorm = sqrt(im_dot(imQs, imQs))

    call im_lincomb(0d0, b, 0d0, b, x)
    call im_lincomb(1d0, b, 0d0, b, imV(:, :, :, :, :, 1))
    beta0 = sqrt(im_dot(b, b))
    relres = 1d0
    if (beta0 .le. 0d0) return
    beta = beta0

    do cyc = 1, max(im_restart, 1)
        call im_lincomb(1d0/beta, imV(:, :, :, :, :, 1), 0d0, b, imV(:, :, :, :, :, 1))
        g(:) = 0d0
        g(1) = beta
        jl = 0
        do j = 1, m
            call im_precond_apply(imV(:, :, :, :, :, j), imz)
            call im_matvec(gdt, imz, imw, unorm)
            nit = nit + 1
            do i = 1, j
                H(i, j) = im_dot(imw, imV(:, :, :, :, :, i))
                call im_lincomb(1d0, imw, -H(i, j), imV(:, :, :, :, :, i), imw)
            end do
            hn = sqrt(im_dot(imw, imw))
            H(j + 1, j) = hn
            if (hn .gt. 0d0) call im_lincomb(1d0/hn, imw, 0d0, imw, imV(:, :, :, :, :, j + 1))
            do i = 1, j - 1
                t = cs(i)*H(i, j) + sn(i)*H(i + 1, j)
                H(i + 1, j) = -sn(i)*H(i, j) + cs(i)*H(i + 1, j)
                H(i, j) = t
            end do
            t = sqrt(H(j, j)**2 + H(j + 1, j)**2)
            cs(j) = H(j, j)/t
            sn(j) = H(j + 1, j)/t
            H(j, j) = t
            H(j + 1, j) = 0d0
            g(j + 1) = -sn(j)*g(j)
            g(j) = cs(j)*g(j)
            jl = j
            relres = abs(g(j + 1))/beta0
            if (relres .le. rtol .or. hn .le. 0d0) exit
        end do

        ! solve the triangular system, x = x + P (V y)
        do k = jl, 1, -1
            t = g(k)
            do i = k + 1, jl
                t = t - H(k, i)*y(i)
            end do
            y(k) = t/H(k, k)
        end do
        call im_lincomb(y(1), imV(:, :, :, :, :, 1), 0d0, b, imw)
        do k = 2, jl
            call im_lincomb(1d0, imw, y(k), imV(:, :, :, :, :, k), imw)
        end do
        call im_precond_apply(imw, imz)
        call im_lincomb(1d0, x, 1d0, imz, x)

        if (relres .le. rtol .or. cyc .eq. max(im_restart, 1)) exit

        ! true residual for the restart: r = b - J x
        call im_matvec(gdt, x, imw, unorm)
        nit = nit + 1
        call im_lincomb(1d0, b, -1d0, imw, imV(:, :, :, :, :, 1))
        beta = sqrt(im_dot(imV(:, :, :, :, :, 1), imV(:, :, :, :, :, 1)))
        relres = beta/beta0
        if (relres .le. rtol) exit
    end do

end subroutine im_gmres

subroutine im_stage_solve(gdt, istage)
    ! Newton-Krylov solution of  G(Q) = Q - gdt R(Q) - imrhs = 0,
    ! starting from the current Q
    use setup3d
    implicit none
    double precision, intent(in) :: gdt
    integer, intent(in) :: istage
    double precision :: gnorm, gnorm0, relres, im_dot, rnorm
    integer :: knewton, nit, nkry

    nkry = 0
    gnorm0 = 1d0
    rnorm = sqrt(im_dot(imrhs, imrhs))
    do knewton = 1, im_maxnewton + 1
        call compresid
        ! imw = -G(Q) = imrhs - Q + gdt R(Q)
        call im_lincomb(1d0, imrhs, -1d0, Q, imdu)
        call im_lincomb(1d0, imdu, gdt, resid, imdu)
        gnorm = sqrt(im_dot(imdu, imdu))
        if (knewton == 1) gnorm0 = gnorm
        if (gnorm .le. max(im_newtontol*gnorm0, 1d-14*rnorm) .or. knewton .gt. im_maxnewton) exit

        ! linearisation state
        call im_lincomb(1d0, Q, 0d0, Q, imQs)
        call im_lincomb(1d0, resid, 0d0, resid, imR0)
        call im_lincomb(1d0, imdu, 0d0, imdu, imK(:, :, :, :, :, 2))     ! right-hand side b = -G
        call im_gmres(gdt, imK(:, :, :, :, :, 2), imdu, im_krylovtol, nit, relres)
        nkry = nkry + nit
        call im_lincomb(1d0, imQs, 1d0, imdu, Q)
    end do

    im_nnewton_tot = im_nnewton_tot + knewton - 1
    im_nkrylov_tot = im_nkrylov_tot + nkry
    im_nsolve_tot = im_nsolve_tot + 1
    if (rank .eq. 0 .and. mod(iter, repiter) == 0) then
        open (22, file='implicit.out', position='append')
        write (22, '(i8,4X,G0.10,3(4X,i5),2(4X,G0.8))') iter, currentDay, istage, knewton - 1, nkry, gnorm0, gnorm
        close (22)
    end if

end subroutine im_stage_solve

subroutine implicit_step
    use setup3d
    implicit none
    include 'mpif.h'

    double precision :: gamd, a31, gdt
    integer :: ns

    call im_alloc

    if (itime .eq. 1) then
        ns = 2
        gamd = 0.5d0
    else
        ns = 3
        gamd = 1d0 - 0.5d0*sqrt(2d0)
    end if
    gdt = gamd*dt

    if (im_precond .eq. 1) then
        if (abs(gdt - im_pc_gdt) .gt. 1d-12*gdt) then
            call im_build_precond(gdt)
        else if (im_pcrebuild .gt. 0) then
            if (mod(iter, im_pcrebuild) == 0) call im_build_precond(gdt)
        end if
    end if

    ! stage 1 (explicit): K1 = R(Q^n)
    call im_lincomb(1d0, Q, 0d0, Q, imQ0)
    call compresid
    call im_lincomb(1d0, resid, 0d0, resid, imK(:, :, :, :, :, 1))

    if (itime .eq. 1) then
        ! trapezoidal rule: Q - dt/2 R(Q) = Q^n + dt/2 K1
        call im_lincomb(1d0, imQ0, gdt, imK(:, :, :, :, :, 1), imrhs)
        call im_stage_solve(gdt, 2)
    else
        ! stage 2 at t^n + 2 gamma dt
        call im_lincomb(1d0, imQ0, gdt, imK(:, :, :, :, :, 1), imrhs)
        call im_stage_solve(gdt, 2)
        ! K2 = (Q2 - rhs)/(gamma dt), stored in imK(1) as the combination a31 (K1 + K2)
        a31 = 0.25d0*sqrt(2d0)
        call im_lincomb(1d0, Q, -1d0, imrhs, imrhs)
        call im_lincomb(a31*dt, imK(:, :, :, :, :, 1), a31*dt/gdt, imrhs, imrhs)
        call im_lincomb(1d0, imQ0, 1d0, imrhs, imrhs)
        ! stage 3 at t^n + dt (stiffly accurate: Q^{n+1} = Q3)
        call im_stage_solve(gdt, 3)
    end if

    ctime = ctime + dt

end subroutine implicit_step

subroutine im_refresh
    ! residual and gradients of the current solution (after an implicit
    ! step or a divergence-cleaning pass the work arrays hold other data)
    use setup3d
    implicit none
    if (ischeme == 1 .and. (itime .ne. 0 .or. dc_freq .gt. 0)) call compresid
end subroutine im_refresh
