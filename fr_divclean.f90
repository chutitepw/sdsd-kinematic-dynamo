! =====================================================================
!  Sub-iterative divergence cleaning for the FR(g_DG)-BR2 scheme
!
!  Preconditioned conjugate gradient minimisation of
!
!        J(B) = 1/2 sum_cells sum_ijk  M_ijk d_ijk^2 ,   M_ijk = w_i w_j w_k |J|_ijk
!
!  where d = D B is the SOLVER divergence, i.e. the trace of the
!  BR2-corrected gradient used by the Powell / GLM source terms:
!
!     d = (1/|J|) sum_dir S_dir . ( d_dir B + g_L' delta_L + g_R' delta_R )
!
!  with the face corrections delta = (common face value) - (own face value)
!     interior / processor faces : delta = 1/2 (B_neighbour - B_own)
!     base, perfect conductor    : delta = -(B.n) n          (B_n = 0)
!     top, radial field          : delta = (B.n) n - B       (B_t = 0)
!  so the boundary conditions are part of the operator, and the cleaned
!  field has a small divergence in the boundary cells as well.
!
!  grad J = H B with H = D^T M D (symmetric positive semi-definite); D^T
!  is the exact discrete transpose of D, including the boundary faces.
!  Preconditioner: the diagonal mass matrix, z = r/M.
!  psi is not changed.
! =====================================================================

subroutine dc_div(y, d)
    ! d = D y
    use setup3d
    implicit none
    include 'mpif.h'
    double precision, intent(in) :: y(3, N, N, N, NCELL)
    double precision, intent(out) :: d(N, N, N, NCELL)

    integer :: ic, is, js, ks, r, sp, x
    integer :: ifinter, ifn, IB, K, nfp, mfp, iface, icleft, icright
    integer :: faml, famr, ifpl, jfpl, kfpl, ifpr, jfpr, kfpr, fl, al, bl, fr, ar, br, sign_l
    double precision :: yl(3), yr(3), d1(3), d2(3), d3(3), normf(3), w, yn, magnorm
    !$acc routine (fr_face_addr) seq

    ! ---- face traces of the local cells on processor interfaces ----
    if (NPROCINT > 0) then
        !$acc  parallel loop collapse(3) present(y,frsb,IBFPROC,IF2C,Gfp2Lfp,Lmat) private(yl)
        do IB = 1, NPROCINT
            do nfp = 1, N
            do mfp = 1, N
                K = IBFPROC(IB)
                ic = IF2C(K, 1)
                faml = Gfp2Lfp(3, mfp, nfp, K)
                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)
                yl(:) = 0d0
                do sp = 1, N
                    if (faml == 1) then
                        yl(:) = yl(:) + Lmat(ifpl, sp)*y(:, sp, jfpl, kfpl, ic)
                    else if (faml == 2) then
                        yl(:) = yl(:) + Lmat(jfpl, sp)*y(:, ifpl, sp, kfpl, ic)
                    else
                        yl(:) = yl(:) + Lmat(kfpl, sp)*y(:, ifpl, jfpl, sp, ic)
                    end if
                end do
                frsb(1:3, mfp, nfp, IB) = yl(1:3)
            end do
            end do
        end do
        call fr_exchange(3)
    end if

    ! ---- interior faces ----
    !$acc  parallel loop collapse(3) present(y,dcdy,IBFINTER,IF2C,Gfp2Lfp,Lmat) private(yl,yr)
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
            ifpr = Gfp2Lfp(8, mfp, nfp, iface)
            jfpr = Gfp2Lfp(9, mfp, nfp, iface)
            kfpr = Gfp2Lfp(10, mfp, nfp, iface)
            yl(:) = 0d0; yr(:) = 0d0
            do sp = 1, N
                if (faml == 1) then
                    yl(:) = yl(:) + Lmat(ifpl, sp)*y(:, sp, jfpl, kfpl, icleft)
                else if (faml == 2) then
                    yl(:) = yl(:) + Lmat(jfpl, sp)*y(:, ifpl, sp, kfpl, icleft)
                else
                    yl(:) = yl(:) + Lmat(kfpl, sp)*y(:, ifpl, jfpl, sp, icleft)
                end if
                if (famr == 1) then
                    yr(:) = yr(:) + Lmat(ifpr, sp)*y(:, sp, jfpr, kfpr, icright)
                else if (famr == 2) then
                    yr(:) = yr(:) + Lmat(jfpr, sp)*y(:, ifpr, sp, kfpr, icright)
                else
                    yr(:) = yr(:) + Lmat(kfpr, sp)*y(:, ifpr, jfpr, sp, icright)
                end if
            end do
            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            call fr_face_addr(famr, ifpr, jfpr, kfpr, N, fr, ar, br)
            dcdy(:, al, bl, fl, icleft) = 0.5d0*(yr(:) - yl(:))
            dcdy(:, ar, br, fr, icright) = 0.5d0*(yl(:) - yr(:))
        end do
        end do
    end do

    ! ---- processor interfaces ----
    if (NPROCINT > 0) then
        !$acc  parallel loop collapse(3) present(y,dcdy,frrb,IBFPROC,IF2C,Gfp2Lfp,Lmat) private(yl)
        do IB = 1, NPROCINT
            do nfp = 1, N
            do mfp = 1, N
                K = IBFPROC(IB)
                ic = IF2C(K, 1)
                faml = Gfp2Lfp(3, mfp, nfp, K)
                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)
                yl(:) = 0d0
                do sp = 1, N
                    if (faml == 1) then
                        yl(:) = yl(:) + Lmat(ifpl, sp)*y(:, sp, jfpl, kfpl, ic)
                    else if (faml == 2) then
                        yl(:) = yl(:) + Lmat(jfpl, sp)*y(:, ifpl, sp, kfpl, ic)
                    else
                        yl(:) = yl(:) + Lmat(kfpl, sp)*y(:, ifpl, jfpl, sp, ic)
                    end if
                end do
                call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
                dcdy(:, al, bl, fl, ic) = 0.5d0*(frrb(1:3, mfp, nfp, IB) - yl(:))
            end do
            end do
        end do
    end if

    ! ---- base of the convection zone: B_n = 0 ----
    !$acc  parallel loop collapse(3) present(y,dcdy,IBFINL,IF2C,Gfp2Lfp,Lmat,S1,S2,S3) private(yl,normf)
    do ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N
            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)
            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)
            yl(:) = 0d0
            do sp = 1, N
                if (faml == 1) then
                    yl(:) = yl(:) + Lmat(ifpl, sp)*y(:, sp, jfpl, kfpl, ic)
                else if (faml == 2) then
                    yl(:) = yl(:) + Lmat(jfpl, sp)*y(:, ifpl, sp, kfpl, ic)
                else
                    yl(:) = yl(:) + Lmat(kfpl, sp)*y(:, ifpl, jfpl, sp, ic)
                end if
            end do
            if (faml == 1) then
                normf(:) = S1(1, :, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                normf(:) = S2(2, :, ifpl, jfpl, kfpl, ic)
            else
                normf(:) = S3(3, :, ifpl, jfpl, kfpl, ic)
            end if
            magnorm = normf(1)**2 + normf(2)**2 + normf(3)**2
            yn = (yl(1)*normf(1) + yl(2)*normf(2) + yl(3)*normf(3))/magnorm
            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            dcdy(:, al, bl, fl, ic) = -yn*normf(:)
        end do
        end do
    end do

    ! ---- top: B_t = 0 ----
    !$acc  parallel loop collapse(3) present(y,dcdy,IBFOUT,IF2C,Gfp2Lfp,Lmat,S1,S2,S3) private(yl,normf)
    do ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N
            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)
            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)
            yl(:) = 0d0
            do sp = 1, N
                if (faml == 1) then
                    yl(:) = yl(:) + Lmat(ifpl, sp)*y(:, sp, jfpl, kfpl, ic)
                else if (faml == 2) then
                    yl(:) = yl(:) + Lmat(jfpl, sp)*y(:, ifpl, sp, kfpl, ic)
                else
                    yl(:) = yl(:) + Lmat(kfpl, sp)*y(:, ifpl, jfpl, sp, ic)
                end if
            end do
            if (faml == 1) then
                normf(:) = S1(1, :, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                normf(:) = S2(2, :, ifpl, jfpl, kfpl, ic)
            else
                normf(:) = S3(3, :, ifpl, jfpl, kfpl, ic)
            end if
            magnorm = normf(1)**2 + normf(2)**2 + normf(3)**2
            yn = (yl(1)*normf(1) + yl(2)*normf(2) + yl(3)*normf(3))/magnorm
            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            dcdy(:, al, bl, fl, ic) = yn*normf(:) - yl(:)
        end do
        end do
    end do

    ! ---- solver divergence at the solution points ----
    !$acc  parallel loop collapse(4) present(y,d,dcdy,frD,frgL,frgR,frSs,Jac) private(d1,d2,d3)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            d1(:) = frgL(is)*dcdy(:, js, ks, 5, ic) + frgR(is)*dcdy(:, js, ks, 6, ic)
            d2(:) = frgL(js)*dcdy(:, is, ks, 3, ic) + frgR(js)*dcdy(:, is, ks, 4, ic)
            d3(:) = frgL(ks)*dcdy(:, is, js, 1, ic) + frgR(ks)*dcdy(:, is, js, 2, ic)
            do r = 1, N
                d1(:) = d1(:) + frD(is, r)*y(:, r, js, ks, ic)
                d2(:) = d2(:) + frD(js, r)*y(:, is, r, ks, ic)
                d3(:) = d3(:) + frD(ks, r)*y(:, is, js, r, ic)
            end do
            w = 0d0
            do x = 1, 3
                w = w + frSs(1, x, is, js, ks, ic)*d1(x) + frSs(2, x, is, js, ks, ic)*d2(x) &
                    + frSs(3, x, is, js, ks, ic)*d3(x)
            end do
            d(is, js, ks, ic) = w/Jac(is, js, ks, ic)
        end do
        end do
        end do
    end do

end subroutine dc_div

subroutine dc_divT(d, g)
    ! g = D^T M d   (gradient of 1/2 sum M d^2 with respect to the field)
    use setup3d
    implicit none
    include 'mpif.h'
    double precision, intent(in) :: d(N, N, N, NCELL)
    double precision, intent(out) :: g(3, N, N, N, NCELL)

    integer :: ic, is, js, ks, r, m, f, a, b
    integer :: ifinter, ifn, IB, K, nfp, mfp, iface, icleft, icright
    integer :: faml, famr, ifpl, jfpl, kfpl, ifpr, jfpr, kfpr, fl, al, bl, fr, ar, br
    double precision :: av(3), al3(3), ar3(3), normf(3), c, an, magnorm, gg(3)
    !$acc routine (fr_face_addr) seq

    ! ---- lifting adjoints at the face points:  a_f = sum_m g'(xi_m) c_m S_dir(m),
    !      c = M d / |J| = w_i w_j w_k d ----
    !$acc parallel loop collapse(4) present(d,dcdy,frSs,frgL,frgR,frw) private(av)
    do ic = 1, NCELL
        do f = 1, 6
        do b = 1, N
        do a = 1, N
            av(:) = 0d0
            do m = 1, N
                if (f == 5) then
                    av(:) = av(:) + frgL(m)*frw(m)*frw(a)*frw(b)*d(m, a, b, ic)*frSs(1, :, m, a, b, ic)
                else if (f == 6) then
                    av(:) = av(:) + frgR(m)*frw(m)*frw(a)*frw(b)*d(m, a, b, ic)*frSs(1, :, m, a, b, ic)
                else if (f == 3) then
                    av(:) = av(:) + frgL(m)*frw(m)*frw(a)*frw(b)*d(a, m, b, ic)*frSs(2, :, a, m, b, ic)
                else if (f == 4) then
                    av(:) = av(:) + frgR(m)*frw(m)*frw(a)*frw(b)*d(a, m, b, ic)*frSs(2, :, a, m, b, ic)
                else if (f == 1) then
                    av(:) = av(:) + frgL(m)*frw(m)*frw(a)*frw(b)*d(a, b, m, ic)*frSs(3, :, a, b, m, ic)
                else
                    av(:) = av(:) + frgR(m)*frw(m)*frw(a)*frw(b)*d(a, b, m, ic)*frSs(3, :, a, b, m, ic)
                end if
            end do
            dcdy(:, a, b, f, ic) = av(:)
        end do
        end do
        end do
    end do

    if (NPROCINT > 0) then
        !$acc  parallel loop collapse(3) present(dcdy,frsb,IBFPROC,IF2C,Gfp2Lfp)
        do IB = 1, NPROCINT
            do nfp = 1, N
            do mfp = 1, N
                K = IBFPROC(IB)
                ic = IF2C(K, 1)
                faml = Gfp2Lfp(3, mfp, nfp, K)
                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)
                call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
                frsb(1:3, mfp, nfp, IB) = dcdy(1:3, al, bl, fl, ic)
            end do
            end do
        end do
        call fr_exchange(3)
    end if

    ! ---- face gradients gamma (overwrite the adjoints) ----
    !$acc  parallel loop collapse(3) present(dcdy,IBFINTER,IF2C,Gfp2Lfp) private(al3,ar3)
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
            ifpr = Gfp2Lfp(8, mfp, nfp, iface)
            jfpr = Gfp2Lfp(9, mfp, nfp, iface)
            kfpr = Gfp2Lfp(10, mfp, nfp, iface)
            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            call fr_face_addr(famr, ifpr, jfpr, kfpr, N, fr, ar, br)
            al3(:) = dcdy(:, al, bl, fl, icleft)
            ar3(:) = dcdy(:, ar, br, fr, icright)
            dcdy(:, al, bl, fl, icleft) = 0.5d0*(ar3(:) - al3(:))
            dcdy(:, ar, br, fr, icright) = 0.5d0*(al3(:) - ar3(:))
        end do
        end do
    end do

    if (NPROCINT > 0) then
        !$acc  parallel loop collapse(3) present(dcdy,frrb,IBFPROC,IF2C,Gfp2Lfp)
        do IB = 1, NPROCINT
            do nfp = 1, N
            do mfp = 1, N
                K = IBFPROC(IB)
                ic = IF2C(K, 1)
                faml = Gfp2Lfp(3, mfp, nfp, K)
                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)
                call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
                dcdy(:, al, bl, fl, ic) = 0.5d0*(frrb(1:3, mfp, nfp, IB) - dcdy(:, al, bl, fl, ic))
            end do
            end do
        end do
    end if

    !$acc  parallel loop collapse(3) present(dcdy,IBFINL,IF2C,Gfp2Lfp,S1,S2,S3) private(al3,normf)
    do ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N
            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)
            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)
            if (faml == 1) then
                normf(:) = S1(1, :, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                normf(:) = S2(2, :, ifpl, jfpl, kfpl, ic)
            else
                normf(:) = S3(3, :, ifpl, jfpl, kfpl, ic)
            end if
            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            al3(:) = dcdy(:, al, bl, fl, ic)
            magnorm = normf(1)**2 + normf(2)**2 + normf(3)**2
            an = (al3(1)*normf(1) + al3(2)*normf(2) + al3(3)*normf(3))/magnorm
            dcdy(:, al, bl, fl, ic) = -an*normf(:)
        end do
        end do
    end do

    !$acc  parallel loop collapse(3) present(dcdy,IBFOUT,IF2C,Gfp2Lfp,S1,S2,S3) private(al3,normf)
    do ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N
            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)
            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)
            if (faml == 1) then
                normf(:) = S1(1, :, ifpl, jfpl, kfpl, ic)
            else if (faml == 2) then
                normf(:) = S2(2, :, ifpl, jfpl, kfpl, ic)
            else
                normf(:) = S3(3, :, ifpl, jfpl, kfpl, ic)
            end if
            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            al3(:) = dcdy(:, al, bl, fl, ic)
            magnorm = normf(1)**2 + normf(2)**2 + normf(3)**2
            an = (al3(1)*normf(1) + al3(2)*normf(2) + al3(3)*normf(3))/magnorm
            dcdy(:, al, bl, fl, ic) = an*normf(:) - al3(:)
        end do
        end do
    end do

    ! ---- volume part + scatter of the face gradients ----
    !$acc  parallel loop collapse(4) present(d,g,dcdy,frD,frL0,frL1,frSs,frw) private(gg)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            gg(:) = frL0(is)*dcdy(:, js, ks, 5, ic) + frL1(is)*dcdy(:, js, ks, 6, ic) &
                    + frL0(js)*dcdy(:, is, ks, 3, ic) + frL1(js)*dcdy(:, is, ks, 4, ic) &
                    + frL0(ks)*dcdy(:, is, js, 1, ic) + frL1(ks)*dcdy(:, is, js, 2, ic)
            do m = 1, N
                gg(:) = gg(:) + frD(m, is)*frw(m)*frw(js)*frw(ks)*d(m, js, ks, ic)*frSs(1, :, m, js, ks, ic) &
                        + frD(m, js)*frw(is)*frw(m)*frw(ks)*d(is, m, ks, ic)*frSs(2, :, is, m, ks, ic) &
                        + frD(m, ks)*frw(is)*frw(js)*frw(m)*d(is, js, m, ic)*frSs(3, :, is, js, m, ic)
            end do
            g(:, is, js, ks, ic) = gg(:)
        end do
        end do
        end do
    end do

end subroutine dc_divT

subroutine dc_rms(d, rmsall, rmsbot, rmstop)
    ! RMS of the solver divergence: all cells, cells on the base of the
    ! convection zone, cells on the top boundary
    use setup3d
    implicit none
    include 'mpif.h'
    double precision, intent(in) :: d(N, N, N, NCELL)
    double precision, intent(out) :: rmsall, rmsbot, rmstop
    double precision :: s(3), sg(3), cnt(2), cntg(2), sq1, sq2, sq3
    integer :: ic, is, js, ks, ifn

    sq1 = 0d0; sq2 = 0d0; sq3 = 0d0
    !$acc parallel loop collapse(4) present(d) reduction(+:sq1)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        sq1 = sq1 + d(is, js, ks, ic)**2
    end do
    end do
    end do
    end do
    !$acc parallel loop collapse(4) present(d,IBFINL,IF2C) reduction(+:sq2)
    do ifn = 1, NINLET
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        sq2 = sq2 + d(is, js, ks, IF2C(IBFINL(ifn), 1))**2
    end do
    end do
    end do
    end do
    !$acc parallel loop collapse(4) present(d,IBFOUT,IF2C) reduction(+:sq3)
    do ifn = 1, NOUTLET
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        sq3 = sq3 + d(is, js, ks, IF2C(IBFOUT(ifn), 1))**2
    end do
    end do
    end do
    end do
    s(1) = sq1; s(2) = sq2; s(3) = sq3
    cnt(1) = dble(NINLET); cnt(2) = dble(NOUTLET)
    call MPI_ALLREDUCE(s, sg, 3, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    call MPI_ALLREDUCE(cnt, cntg, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    rmsall = sqrt(sg(1)/(dble(NCELLGLOB)*N*N*N))
    rmsbot = sqrt(sg(2)/(max(cntg(1), 1d0)*N*N*N))
    rmstop = sqrt(sg(3)/(max(cntg(2), 1d0)*N*N*N))

end subroutine dc_rms

subroutine dc_alloc
    use setup3d
    implicit none

    if (allocated(dcy)) return
    allocate (dcy(3, N, N, N, NCELL), dcr(3, N, N, N, NCELL), dcp(3, N, N, N, NCELL), dcq(3, N, N, N, NCELL))
    allocate (dcd(N, N, N, NCELL), dcdp(N, N, N, NCELL), dcdy(3, N, N, 6, NCELL))
    !$acc enter data create(dcy, dcr, dcp, dcq, dcd, dcdp, dcdy)
    if (rank .eq. 0) then
        open (21, file='divclean.out', status='unknown')
        write (21, '(a)') 'ITER    Day    CGiters    rms_before    rms_after    rmsBase_before    rmsBase_after'// &
            '    rmsTop_before    rmsTop_after'
        close (21)
    end if

end subroutine dc_alloc

subroutine divclean(verbose)
    ! conjugate gradient sub-iterations on B (Q(1:3)).  Nothing is done
    ! unless the global RMS of div(B) exceeds dc_trig.
    use setup3d
    implicit none
    include 'mpif.h'

    integer, intent(in) :: verbose
    integer :: ic, is, js, ks, kit, x
    double precision :: rms, rmsb, rmst, rms0, rmsb0, rmst0, rho, rhonew, sig, alf, bet, loc, rm

    call dc_alloc

    !$acc parallel loop collapse(4) present(dcy,Q)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        dcy(1:3, is, js, ks, ic) = Q(1:3, is, js, ks, ic)
    end do
    end do
    end do
    end do

    call dc_div(dcy, dcd)
    call dc_rms(dcd, rms0, rmsb0, rmst0)
    if (rms0 .le. dc_trig) return

    ! r0 = -grad J,  p0 = z0 = r0/M,  rho0 = r0.z0
    call dc_divT(dcd, dcr)
    loc = 0d0
    !$acc parallel loop collapse(4) present(dcr,dcp,Jac,frw) reduction(+:loc)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        rm = 1d0/(frw(is)*frw(js)*frw(ks)*Jac(is, js, ks, ic))
        do x = 1, 3
            dcr(x, is, js, ks, ic) = -dcr(x, is, js, ks, ic)
            dcp(x, is, js, ks, ic) = dcr(x, is, js, ks, ic)*rm
            loc = loc + dcr(x, is, js, ks, ic)*dcp(x, is, js, ks, ic)
        end do
    end do
    end do
    end do
    end do
    call MPI_ALLREDUCE(loc, rho, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)

    rms = rms0; rmsb = rmsb0; rmst = rmst0
    kit = 0
    do while (rms .gt. dc_tol .and. kit .lt. dc_maxit .and. rho .gt. 0d0)

        call dc_div(dcp, dcdp)
        call dc_divT(dcdp, dcq)

        loc = 0d0
        !$acc parallel loop collapse(4) present(dcp,dcq) reduction(+:loc)
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            do x = 1, 3
                loc = loc + dcp(x, is, js, ks, ic)*dcq(x, is, js, ks, ic)
            end do
        end do
        end do
        end do
        end do
        call MPI_ALLREDUCE(loc, sig, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
        if (sig .le. 0d0) exit
        alf = rho/sig

        loc = 0d0
        !$acc parallel loop collapse(4) present(dcy,dcr,dcp,dcq,dcd,dcdp,Jac,frw) reduction(+:loc)
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            rm = 1d0/(frw(is)*frw(js)*frw(ks)*Jac(is, js, ks, ic))
            dcd(is, js, ks, ic) = dcd(is, js, ks, ic) + alf*dcdp(is, js, ks, ic)
            do x = 1, 3
                dcy(x, is, js, ks, ic) = dcy(x, is, js, ks, ic) + alf*dcp(x, is, js, ks, ic)
                dcr(x, is, js, ks, ic) = dcr(x, is, js, ks, ic) - alf*dcq(x, is, js, ks, ic)
                loc = loc + dcr(x, is, js, ks, ic)**2*rm
            end do
        end do
        end do
        end do
        end do
        call MPI_ALLREDUCE(loc, rhonew, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
        bet = rhonew/rho
        rho = rhonew

        !$acc parallel loop collapse(4) present(dcr,dcp,Jac,frw)
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            rm = 1d0/(frw(is)*frw(js)*frw(ks)*Jac(is, js, ks, ic))
            do x = 1, 3
                dcp(x, is, js, ks, ic) = dcr(x, is, js, ks, ic)*rm + bet*dcp(x, is, js, ks, ic)
            end do
        end do
        end do
        end do
        end do

        kit = kit + 1
        call dc_rms(dcd, rms, rmsb, rmst)
    end do

    if (kit .gt. 0) then
        !$acc parallel loop collapse(4) present(dcy,Q)
        do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            Q(1:3, is, js, ks, ic) = dcy(1:3, is, js, ks, ic)
        end do
        end do
        end do
        end do
    end if

    if (rank .eq. 0) then
        open (21, file='divclean.out', position='append')
        write (21, '(i8,4X,G0.10,4X,i5,6(4X,G0.8))') iter, currentDay, kit, rms0, rms, rmsb0, rmsb, rmst0, rmst
        close (21)
        if (verbose .ne. 0) write (*, '(a,i8,a,i4,a,G0.6,a,G0.6,a,G0.6,a,G0.6,a,G0.6,a,G0.6,a)') &
            'divclean: iter ', iter, ', ', kit, ' CG its, RMS div(B) ', rms0, ' -> ', rms, &
            '  (base ', rmsb0, ' -> ', rmsb, ', top ', rmst0, ' -> ', rmst, ')'
    end if

end subroutine divclean

subroutine dc_selftest
    ! checks <p, D^T M D q> = <q, D^T M D p> and <M D p, D q> = <p, D^T M D q>
    use setup3d
    implicit none
    include 'mpif.h'
    integer :: ic, is, js, ks, x
    double precision :: a(3), ag(3), h

    call dc_alloc
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        do x = 1, 3
            call random_number(h); dcp(x, is, js, ks, ic) = h - 0.5d0
            call random_number(h); dcy(x, is, js, ks, ic) = h - 0.5d0
        end do
    end do
    end do
    end do
    end do
    !$acc update device(dcp, dcy)
    call dc_div(dcp, dcdp)
    call dc_divT(dcdp, dcq)          ! H p
    call dc_div(dcy, dcd)
    call dc_divT(dcd, dcr)           ! H y
    !$acc update host(dcq, dcr, dcd, dcdp)
    a = 0d0
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        do x = 1, 3
            a(1) = a(1) + dcy(x, is, js, ks, ic)*dcq(x, is, js, ks, ic)
            a(2) = a(2) + dcp(x, is, js, ks, ic)*dcr(x, is, js, ks, ic)
        end do
        a(3) = a(3) + frw(is)*frw(js)*frw(ks)*Jac(is, js, ks, ic)*dcd(is, js, ks, ic)*dcdp(is, js, ks, ic)
    end do
    end do
    end do
    end do
    call MPI_ALLREDUCE(a, ag, 3, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)
    if (rank .eq. 0) then
        write (*, '(a,3(1x,ES22.15))') ' dc_selftest <y,Hp> <p,Hy> <MDy,Dp>:', ag
    end if

end subroutine dc_selftest
