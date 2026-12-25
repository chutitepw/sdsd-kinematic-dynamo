! =====================================================================
!  FR(g_DG) + BR2 residual of the GLM induction system
!
!     dQ/dt = resid = -(1/|J|) div~( F~_inv - F~_vis ) - M
!
!  Algorithm for one residual evaluation (compact stencil, one halo
!  exchange of face data):
!    1. fr_gradD    : uncorrected gradient at the SPs            -> nablaQs
!    2. fr_faces    : common solution, BR2 face gradients, Rusanov
!                     + BR2 common fluxes, boundary conditions   -> frFc, frdQ
!    3. fr_gradcorr : add the six face liftings (g_DG)           -> nablaQs
!    4. fr_fluxdiv  : discontinuous flux at the SPs, corrected
!                     flux divergence, source terms              -> resid
! =====================================================================

subroutine fr_compresid
    implicit none

    call fr_gradD
    call fr_faces
    call fr_gradcorr
    call fr_fluxdiv

end subroutine fr_compresid

subroutine fr_gradD
    ! element-local (uncorrected) gradient at the solution points
    !   grad Q = (1/|J|) sum_d S_d dQ/dxi_d
    use setup3d
    implicit none
    integer :: ic, is, js, ks, r, x
    double precision, dimension(numv) :: d1, d2, d3
    double precision :: rj

    !$acc  parallel loop collapse(4) private(d1,d2,d3) &
    !$acc& present(Q,nablaQs,frD,frSs,Jac)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            d1(:) = 0d0; d2(:) = 0d0; d3(:) = 0d0
            do r = 1, N
                d1(:) = d1(:) + frD(is, r)*Q(:, r, js, ks, ic)
                d2(:) = d2(:) + frD(js, r)*Q(:, is, r, ks, ic)
                d3(:) = d3(:) + frD(ks, r)*Q(:, is, js, r, ic)
            end do
            rj = 1d0/Jac(is, js, ks, ic)
            do x = 1, 3
                nablaQs(:, x, is, js, ks, ic) = (frSs(1, x, is, js, ks, ic)*d1(:) &
                                                 + frSs(2, x, is, js, ks, ic)*d2(:) &
                                                 + frSs(3, x, is, js, ks, ic)*d3(:))*rj
            end do
        end do
        end do
        end do
    end do

end subroutine fr_gradD

subroutine fr_gradcorr
    ! add the liftings of the six face jumps (Qcom - Qown) with the
    ! derivative of the g_DG correction functions
    use setup3d
    implicit none
    integer :: ic, is, js, ks, x
    double precision, dimension(numv) :: d1, d2, d3
    double precision :: rj

    !$acc  parallel loop collapse(4) private(d1,d2,d3) &
    !$acc& present(nablaQs,frdQ,frgL,frgR,frSs,Jac)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            d1(:) = frgL(is)*frdQ(:, js, ks, 5, ic) + frgR(is)*frdQ(:, js, ks, 6, ic)
            d2(:) = frgL(js)*frdQ(:, is, ks, 3, ic) + frgR(js)*frdQ(:, is, ks, 4, ic)
            d3(:) = frgL(ks)*frdQ(:, is, js, 1, ic) + frgR(ks)*frdQ(:, is, js, 2, ic)
            rj = 1d0/Jac(is, js, ks, ic)
            do x = 1, 3
                nablaQs(:, x, is, js, ks, ic) = nablaQs(:, x, is, js, ks, ic) &
                                                + (frSs(1, x, is, js, ks, ic)*d1(:) &
                                                   + frSs(2, x, is, js, ks, ic)*d2(:) &
                                                   + frSs(3, x, is, js, ks, ic)*d3(:))*rj
            end do
        end do
        end do
        end do
    end do

end subroutine fr_gradcorr

subroutine fr_commonflux(Ql, Qr, ul, ur, gl, gr, cl, cr, normf, sign_l, sign_r, etause, penal, &
                         Fcl, Fcr, dQl, dQr)
    ! common fluxes at an interior / processor face point.
    !   inviscid : Rusanov (unchanged from the SD code)
    !   resistive: BR2 - average of F_vis evaluated with the face gradients
    !              grad Q^D|_f + eta_f r_f  of the two sides, where r_f is
    !              the lifting of this face's jump only (compact stencil)
    use setup3d, only: numv
    implicit none
    !$acc routine seq
    double precision, intent(in) :: Ql(numv), Qr(numv), ul(3), ur(3), gl(numv, 3), gr(numv, 3)
    double precision, intent(in) :: cl(3), cr(3), normf(3), etause, penal
    integer, intent(in) :: sign_l, sign_r
    double precision, intent(out) :: Fcl(numv), Fcr(numv), dQl(numv), dQr(numv)
    double precision :: Fnl(numv), Fnr(numv), g2(numv, 3), Fv(numv), Gv(numv), Hv(numv), Fvn(numv), eigv
    integer :: x
    !$acc routine (getrusanovflux) seq
    !$acc routine (getVfluxvectors) seq

    dQl(:) = 0.5d0*(Qr(:) - Ql(:))
    dQr(:) = -dQl(:)

    call getrusanovflux(ul, ur, Ql, Qr, Fnl, Fnr, normf, sign_l, sign_r, eigv)

    do x = 1, 3
        g2(:, x) = gl(:, x) + penal*cl(x)*dQl(:)
    end do
    call getVfluxvectors(g2, Fv, Gv, Hv, etause)
    Fvn(:) = Fv(:)*normf(1) + Gv(:)*normf(2) + Hv(:)*normf(3)

    do x = 1, 3
        g2(:, x) = gr(:, x) + penal*cr(x)*dQr(:)
    end do
    call getVfluxvectors(g2, Fv, Gv, Hv, etause)
    Fvn(:) = 0.5d0*(Fvn(:) + Fv(:)*normf(1) + Gv(:)*normf(2) + Hv(:)*normf(3))

    Fcl(:) = Fnl(:) - Fvn(:)
    Fcr(:) = Fnr(:) - dble(sign_l*sign_r)*Fvn(:)

end subroutine fr_commonflux

subroutine fr_bcstate(ibc, Ql, nx, ny, nz, Qr)
    ! ghost state of the boundary conditions (unchanged from the SD code)
    !   ibc = 1 : base of the convection zone, perfect conductor
    !             B_n(ghost) = -B_n, B_t(ghost) = B_t, psi(ghost) = psi
    !             => common state: B_n = 0, B_t and psi from the interior
    !   ibc = 2 : top, radial field
    !             B_n(ghost) = B_n, B_t(ghost) = -B_t, psi(ghost) = -psi
    !             => common state: B_t = 0, psi = 0, B_n from the interior
    use setup3d, only: numv
    implicit none
    !$acc routine seq
    integer, intent(in) :: ibc
    double precision, intent(in) :: Ql(numv), nx, ny, nz
    double precision, intent(out) :: Qr(numv)
    double precision :: Bn

    Bn = Ql(1)*nx + Ql(2)*ny + Ql(3)*nz
    if (ibc == 1) then
        Qr(1) = Ql(1) - 2d0*Bn*nx
        Qr(2) = Ql(2) - 2d0*Bn*ny
        Qr(3) = Ql(3) - 2d0*Bn*nz
        Qr(4) = Ql(4)
    else
        Qr(1) = 2d0*Bn*nx - Ql(1)
        Qr(2) = 2d0*Bn*ny - Ql(2)
        Qr(3) = 2d0*Bn*nz - Ql(3)
        Qr(4) = -Ql(4)
    end if

end subroutine fr_bcstate

subroutine fr_bcflux(ibc, Ql, ul, gl, cl, normf, sign_l, etause, penal, Fc, dQ)
    ! common flux and jump at a boundary face point
    use setup3d, only: numv
    implicit none
    !$acc routine seq
    integer, intent(in) :: ibc, sign_l
    double precision, intent(in) :: Ql(numv), ul(3), gl(numv, 3), cl(3), normf(3), etause, penal
    double precision, intent(out) :: Fc(numv), dQ(numv)
    double precision :: Qr(numv), Fnl(numv), Fnr(numv), g2(numv, 3), Fv(numv), Gv(numv), Hv(numv)
    double precision :: magnorm, nx, ny, nz, eigv
    integer :: x, sign_r
    !$acc routine (getrusanovflux) seq
    !$acc routine (getVfluxvectors_pc) seq
    !$acc routine (getVfluxvectors_pr) seq
    !$acc routine (fr_bcstate) seq

    magnorm = dsqrt(normf(1)**2 + normf(2)**2 + normf(3)**2)
    ! outward unit normal
    nx = normf(1)*sign_l/magnorm
    ny = normf(2)*sign_l/magnorm
    nz = normf(3)*sign_l/magnorm

    call fr_bcstate(ibc, Ql, nx, ny, nz, Qr)
    dQ(:) = 0.5d0*(Qr(:) - Ql(:))

    sign_r = 1
    call getrusanovflux(ul, ul, Ql, Qr, Fnl, Fnr, normf, sign_l, sign_r, eigv)

    ! BR2 boundary gradient: interior gradient + lifting of the boundary jump
    do x = 1, 3
        g2(:, x) = gl(:, x) + penal*cl(x)*dQ(:)
    end do

    ! the SD code passes the inward normal to the gradient boundary
    ! conditions (the spherical tensor operations are invariant under n -> -n)
    if (ibc == 1) then
        call getVfluxvectors_pc(g2, Fv, Gv, Hv, -nx, -ny, -nz, etause)
    else
        call getVfluxvectors_pr(g2, Fv, Gv, Hv, -nx, -ny, -nz, etause)
    end if

    Fc(:) = Fnl(:) - (Fv(:)*normf(1) + Gv(:)*normf(2) + Hv(:)*normf(3))

end subroutine fr_bcflux

subroutine fr_faces
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: ifinter, ifn, IB, K, nfp, mfp, iface, icleft, icright, ic
    integer :: faml, famr, ifpl, jfpl, kfpl, ifpr, jfpr, kfpr
    integer :: fl, al, bl, fr, ar, br, sign_l, sign_r, sdum, x, v, m
    double precision, dimension(numv) :: Ql, Qr, Fcl, Fcr, dQl, dQr
    double precision :: gdl(numv, 3), gdr(numv, 3), ul(3), ur(3), cl(3), cr(3), normf(3), normr(3)
    double precision :: etal, etar, penal
    ! work variables of fr_trace.inc
    integer :: fam_, ifp_, jfp_, kfp_, ic_, sp_, is_, js_, ks_, sgn_
    double precision :: Qf_(numv), gf_(numv, 3), uf_(3), nrm_(3), etaf_, w_

    !$acc routine (fr_face_addr) seq
    !$acc routine (fr_commonflux) seq
    !$acc routine (fr_bcflux) seq

    penal = br2_eta

    ! ------------------------------------------------------------------
    ! processor interfaces: pack [u, Q, grad Q^D] of the local trace
    ! ------------------------------------------------------------------
    if (NPROCINT > 0) then
        !$acc  parallel loop collapse(3) present(frsb,IBFPROC,IF2C,Gfp2Lfp) &
        !$acc& present(Q,nablaQs,Lmat,S1,S2,S3,preUifp,preUjfp,preUkfp,etaifp,etajfp,etakfp) &
        !$acc& private(Ql,gdl,ul,normf,Qf_,gf_,uf_,nrm_)
        do IB = 1, NPROCINT
            do nfp = 1, N
            do mfp = 1, N
                K = IBFPROC(IB)
                ic = IF2C(K, 1)
                faml = Gfp2Lfp(3, mfp, nfp, K)
                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)
                fam_ = faml; ifp_ = ifpl; jfp_ = jfpl; kfp_ = kfpl; ic_ = ic
            include 'fr_trace.inc'
                Ql(:) = Qf_(:); gdl(:, :) = gf_(:, :); ul(:) = uf_(:); etal = etaf_; normf(:) = nrm_(:); sign_l = sgn_
                frsb(1:3, mfp, nfp, IB) = ul(1:3)
                frsb(4:3 + numv, mfp, nfp, IB) = Ql(1:numv)
                do x = 1, 3
                    do v = 1, numv
                        frsb(3 + numv + (x - 1)*numv + v, mfp, nfp, IB) = gdl(v, x)
                    end do
                end do
            end do
            end do
        end do

        call fr_exchange(frnvx)
    end if

    ! ------------------------------------------------------------------
    ! interior faces
    ! ------------------------------------------------------------------
    !$acc  parallel loop collapse(3) present(IBFINTER,IF2C,Gfp2Lfp,frFc,frdQ,frcl) &
    !$acc& present(Q,nablaQs,Lmat,S1,S2,S3,preUifp,preUjfp,preUkfp,etaifp,etajfp,etakfp) &
    !$acc& private(Ql,Qr,gdl,gdr,ul,ur,cl,cr,normf,normr,Fcl,Fcr,dQl,dQr,Qf_,gf_,uf_,nrm_)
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

            fam_ = faml; ifp_ = ifpl; jfp_ = jfpl; kfp_ = kfpl; ic_ = icleft
            include 'fr_trace.inc'
            Ql(:) = Qf_(:); gdl(:, :) = gf_(:, :); ul(:) = uf_(:); etal = etaf_; normf(:) = nrm_(:); sign_l = sgn_
            fam_ = famr; ifp_ = ifpr; jfp_ = jfpr; kfp_ = kfpr; ic_ = icright
            include 'fr_trace.inc'
            Qr(:) = Qf_(:); gdr(:, :) = gf_(:, :); ur(:) = uf_(:); etar = etaf_; normr(:) = nrm_(:); sdum = sgn_
            ! sign_r = -1 when the face is the "upper" face of the right cell
            sign_r = -sdum

            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            call fr_face_addr(famr, ifpr, jfpr, kfpr, N, fr, ar, br)
            cl(:) = frcl(:, al, bl, fl, icleft)
            cr(:) = frcl(:, ar, br, fr, icright)

            call fr_commonflux(Ql, Qr, ul, ur, gdl, gdr, cl, cr, normf, sign_l, sign_r, etal, penal, &
                               Fcl, Fcr, dQl, dQr)

            frFc(:, al, bl, fl, icleft) = Fcl(:)
            frdQ(:, al, bl, fl, icleft) = dQl(:)
            frFc(:, ar, br, fr, icright) = Fcr(:)
            frdQ(:, ar, br, fr, icright) = dQr(:)

        end do
        end do
    end do

    ! ------------------------------------------------------------------
    ! processor interfaces
    ! ------------------------------------------------------------------
    if (NPROCINT > 0) then
        !$acc  parallel loop collapse(3) present(IBFPROC,IF2C,Gfp2Lfp,frFc,frdQ,frcl,frclr,frrb) &
        !$acc& present(Q,nablaQs,Lmat,S1,S2,S3,preUifp,preUjfp,preUkfp,etaifp,etajfp,etakfp) &
        !$acc& private(Ql,Qr,gdl,gdr,ul,ur,cl,cr,normf,Fcl,Fcr,dQl,dQr,Qf_,gf_,uf_,nrm_)
        do IB = 1, NPROCINT
            do nfp = 1, N
            do mfp = 1, N

                K = IBFPROC(IB)
                ic = IF2C(K, 1)

                faml = Gfp2Lfp(3, mfp, nfp, K)
                ifpl = Gfp2Lfp(5, mfp, nfp, K)
                jfpl = Gfp2Lfp(6, mfp, nfp, K)
                kfpl = Gfp2Lfp(7, mfp, nfp, K)

                fam_ = faml; ifp_ = ifpl; jfp_ = jfpl; kfp_ = kfpl; ic_ = ic
            include 'fr_trace.inc'
                Ql(:) = Qf_(:); gdl(:, :) = gf_(:, :); ul(:) = uf_(:); etal = etaf_; normf(:) = nrm_(:); sign_l = sgn_

                if (IF2C(K, 4) .eq. 2 .or. IF2C(K, 4) .eq. 4 .or. IF2C(K, 4) .eq. 6) then
                    sign_r = -1
                else
                    sign_r = 1
                end if

                ur(1:3) = frrb(1:3, mfp, nfp, IB)
                Qr(1:numv) = frrb(4:3 + numv, mfp, nfp, IB)
                do x = 1, 3
                    do v = 1, numv
                        gdr(v, x) = frrb(3 + numv + (x - 1)*numv + v, mfp, nfp, IB)
                    end do
                end do

                call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
                cl(:) = frcl(:, al, bl, fl, ic)
                cr(:) = frclr(:, mfp, nfp, IB)

                call fr_commonflux(Ql, Qr, ul, ur, gdl, gdr, cl, cr, normf, sign_l, sign_r, etal, penal, &
                                   Fcl, Fcr, dQl, dQr)

                frFc(:, al, bl, fl, ic) = Fcl(:)
                frdQ(:, al, bl, fl, ic) = dQl(:)

            end do
            end do
        end do
    end if

    ! ------------------------------------------------------------------
    ! boundary faces: m = 1 base of the convection zone (INLET,
    ! perfectly conducting), m = 2 top (OUTLET, radial field)
    ! ------------------------------------------------------------------
    !$acc  parallel loop collapse(3) present(IBFINL,IF2C,Gfp2Lfp,frFc,frdQ,frcl) &
    !$acc& present(Q,nablaQs,Lmat,S1,S2,S3,preUifp,preUjfp,preUkfp,etaifp,etajfp,etakfp) &
    !$acc& private(Ql,gdl,ul,cl,normf,Fcl,dQl,Qf_,gf_,uf_,nrm_)
    do ifn = 1, NINLET
        do nfp = 1, N
        do mfp = 1, N
            iface = IBFINL(ifn)
            ic = IF2C(iface, 1)
            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)
            fam_ = faml; ifp_ = ifpl; jfp_ = jfpl; kfp_ = kfpl; ic_ = ic
            include 'fr_trace.inc'
            Ql(:) = Qf_(:); gdl(:, :) = gf_(:, :); ul(:) = uf_(:); etal = etaf_; normf(:) = nrm_(:); sign_l = sgn_
            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            cl(:) = frcl(:, al, bl, fl, ic)
            m = 1
            call fr_bcflux(m, Ql, ul, gdl, cl, normf, sign_l, etal, penal, Fcl, dQl)
            frFc(:, al, bl, fl, ic) = Fcl(:)
            frdQ(:, al, bl, fl, ic) = dQl(:)
        end do
        end do
    end do

    !$acc  parallel loop collapse(3) present(IBFOUT,IF2C,Gfp2Lfp,frFc,frdQ,frcl) &
    !$acc& present(Q,nablaQs,Lmat,S1,S2,S3,preUifp,preUjfp,preUkfp,etaifp,etajfp,etakfp) &
    !$acc& private(Ql,gdl,ul,cl,normf,Fcl,dQl,Qf_,gf_,uf_,nrm_)
    do ifn = 1, NOUTLET
        do nfp = 1, N
        do mfp = 1, N
            iface = IBFOUT(ifn)
            ic = IF2C(iface, 1)
            faml = Gfp2Lfp(3, mfp, nfp, iface)
            ifpl = Gfp2Lfp(5, mfp, nfp, iface)
            jfpl = Gfp2Lfp(6, mfp, nfp, iface)
            kfpl = Gfp2Lfp(7, mfp, nfp, iface)
            fam_ = faml; ifp_ = ifpl; jfp_ = jfpl; kfp_ = kfpl; ic_ = ic
            include 'fr_trace.inc'
            Ql(:) = Qf_(:); gdl(:, :) = gf_(:, :); ul(:) = uf_(:); etal = etaf_; normf(:) = nrm_(:); sign_l = sgn_
            call fr_face_addr(faml, ifpl, jfpl, kfpl, N, fl, al, bl)
            cl(:) = frcl(:, al, bl, fl, ic)
            m = 2
            call fr_bcflux(m, Ql, ul, gdl, cl, normf, sign_l, etal, penal, Fcl, dQl)
            frFc(:, al, bl, fl, ic) = Fcl(:)
            frdQ(:, al, bl, fl, ic) = dQl(:)
        end do
        end do
    end do

end subroutine fr_faces

subroutine fr_fluxdiv
    ! discontinuous transformed flux at the SPs, FR-corrected flux
    ! divergence and the non-conservative source terms
    use setup3d
    implicit none
    integer :: ic, is, js, ks, r, d
    double precision, dimension(numv) :: Qs, F, G, H, Fv, Gv, Hv, dF, FdL, FdR
    double precision :: nq(numv, 3), preU(3), etause
    double precision :: divB, psi, Bx, By, Bz, ux, uy, uz, dpsidx, dpsidy, dpsidz

    !$acc routine (getIfluxvectors) seq
    !$acc routine (getVfluxvectors) seq

    !$acc  parallel loop collapse(4) private(Qs,F,G,H,Fv,Gv,Hv,nq,preU) &
    !$acc& present(Q,nablaQs,preUsp,etasp,frSs,frFd)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            Qs(:) = Q(:, is, js, ks, ic)
            preU(:) = preUsp(:, is, js, ks, ic)
            nq(:, :) = nablaQs(:, :, is, js, ks, ic)
            etause = etasp(is, js, ks, ic)
            call getIfluxvectors(preU, Qs, F, G, H)
            call getVfluxvectors(nq, Fv, Gv, Hv, etause)
            F(:) = F(:) - Fv(:)
            G(:) = G(:) - Gv(:)
            H(:) = H(:) - Hv(:)
            do d = 1, 3
                frFd(:, d, is, js, ks, ic) = F(:)*frSs(d, 1, is, js, ks, ic) &
                                             + G(:)*frSs(d, 2, is, js, ks, ic) &
                                             + H(:)*frSs(d, 3, is, js, ks, ic)
            end do
        end do
        end do
        end do
    end do

    !$acc  parallel loop collapse(4) private(dF,FdL,FdR) &
    !$acc& present(resid,Jac,frD,frL0,frL1,frgL,frgR,frFd,frFc,Q,nablaQs,preUsp)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N

            ! xi direction
            dF(:) = 0d0; FdL(:) = 0d0; FdR(:) = 0d0
            do r = 1, N
                dF(:) = dF(:) + frD(is, r)*frFd(:, 1, r, js, ks, ic)
                FdL(:) = FdL(:) + frL0(r)*frFd(:, 1, r, js, ks, ic)
                FdR(:) = FdR(:) + frL1(r)*frFd(:, 1, r, js, ks, ic)
            end do
            resid(:, is, js, ks, ic) = dF(:) + (frFc(:, js, ks, 5, ic) - FdL(:))*frgL(is) &
                                       + (frFc(:, js, ks, 6, ic) - FdR(:))*frgR(is)

            ! eta direction
            dF(:) = 0d0; FdL(:) = 0d0; FdR(:) = 0d0
            do r = 1, N
                dF(:) = dF(:) + frD(js, r)*frFd(:, 2, is, r, ks, ic)
                FdL(:) = FdL(:) + frL0(r)*frFd(:, 2, is, r, ks, ic)
                FdR(:) = FdR(:) + frL1(r)*frFd(:, 2, is, r, ks, ic)
            end do
            resid(:, is, js, ks, ic) = resid(:, is, js, ks, ic) + dF(:) &
                                       + (frFc(:, is, ks, 3, ic) - FdL(:))*frgL(js) &
                                       + (frFc(:, is, ks, 4, ic) - FdR(:))*frgR(js)

            ! zeta direction
            dF(:) = 0d0; FdL(:) = 0d0; FdR(:) = 0d0
            do r = 1, N
                dF(:) = dF(:) + frD(ks, r)*frFd(:, 3, is, js, r, ic)
                FdL(:) = FdL(:) + frL0(r)*frFd(:, 3, is, js, r, ic)
                FdR(:) = FdR(:) + frL1(r)*frFd(:, 3, is, js, r, ic)
            end do
            resid(:, is, js, ks, ic) = resid(:, is, js, ks, ic) + dF(:) &
                                       + (frFc(:, is, js, 1, ic) - FdL(:))*frgL(ks) &
                                       + (frFc(:, is, js, 2, ic) - FdR(:))*frgR(ks)

            resid(:, is, js, ks, ic) = -resid(:, is, js, ks, ic)/Jac(is, js, ks, ic)

            ! non-conservative source terms (Powell + GLM), as in the SD code
            divB = nablaQs(1, 1, is, js, ks, ic) + &
                   nablaQs(2, 2, is, js, ks, ic) + &
                   nablaQs(3, 3, is, js, ks, ic)

            Bx = Q(1, is, js, ks, ic)
            By = Q(2, is, js, ks, ic)
            Bz = Q(3, is, js, ks, ic)
            psi = Q(4, is, js, ks, ic)

            ux = preUsp(1, is, js, ks, ic)
            uy = preUsp(2, is, js, ks, ic)
            uz = preUsp(3, is, js, ks, ic)

            dpsidx = nablaQs(4, 1, is, js, ks, ic)
            dpsidy = nablaQs(4, 2, is, js, ks, ic)
            dpsidz = nablaQs(4, 3, is, js, ks, ic)

            resid(1, is, js, ks, ic) = resid(1, is, js, ks, ic) - divB*ux - Bx*magDecayInv
            resid(2, is, js, ks, ic) = resid(2, is, js, ks, ic) - divB*uy - By*magDecayInv
            resid(3, is, js, ks, ic) = resid(3, is, js, ks, ic) - divB*uz - Bz*magDecayInv

            resid(4, is, js, ks, ic) = resid(4, is, js, ks, ic) - alpha*psi &
                                       - (dpsidx*ux + dpsidy*uy + dpsidz*uz)

        end do
        end do
        end do
    end do

end subroutine fr_fluxdiv

subroutine fr_getGlobDivB(divBout)
    ! updates nablaQs (BR2-corrected gradient) and returns the global
    ! RMS of the solver divergence of B over all solution points
    use setup3d
    implicit none
    include 'mpif.h'
    double precision, intent(out) :: divBout
    double precision :: divBloc, divBglob
    integer :: ic, is, js, ks

    call fr_gradD
    call fr_faces
    call fr_gradcorr

    divBloc = 0.d0
    !$acc parallel loop collapse(4) copy(divBloc) reduction(+:divBloc) present(nablaQs)
    do ic = 1, NCELL
    do ks = 1, N
    do js = 1, N
    do is = 1, N
        divBloc = divBloc + (nablaQs(1, 1, is, js, ks, ic) + &
                             nablaQs(2, 2, is, js, ks, ic) + &
                             nablaQs(3, 3, is, js, ks, ic))**2
    end do
    end do
    end do
    end do

    call MPI_ALLREDUCE(divBloc, divBglob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, IERROR)

    divBout = sqrt(divBglob/(dble(NCELLGLOB)*N*N*N))

end subroutine fr_getGlobDivB

subroutine fr_fill_Qvf
    ! B at the flux points for the perturbation limiters of calc_perturb:
    ! interior flux points are interpolated, face points hold the common
    ! solution of the latest residual evaluation
    use setup3d
    implicit none
    integer :: ic, ifp, jfp, kfp, sp
    double precision :: Qf(numv)

    !$acc parallel loop collapse(4) private(Qf) present(Q,Lmat,Qvfi,Qvfj,Qvfk,frdQ)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 1, N
        do ifp = 1, N + 1
            Qf(:) = 0d0
            do sp = 1, N
                Qf(:) = Qf(:) + Q(:, sp, jfp, kfp, ic)*Lmat(ifp, sp)
            end do
            if (ifp == 1) Qf(:) = Qf(:) + frdQ(:, jfp, kfp, 5, ic)
            if (ifp == N + 1) Qf(:) = Qf(:) + frdQ(:, jfp, kfp, 6, ic)
            Qvfi(:, ifp, jfp, kfp, ic) = Qf(:)

            Qf(:) = 0d0
            do sp = 1, N
                Qf(:) = Qf(:) + Q(:, jfp, sp, kfp, ic)*Lmat(ifp, sp)
            end do
            if (ifp == 1) Qf(:) = Qf(:) + frdQ(:, jfp, kfp, 3, ic)
            if (ifp == N + 1) Qf(:) = Qf(:) + frdQ(:, jfp, kfp, 4, ic)
            Qvfj(:, jfp, ifp, kfp, ic) = Qf(:)

            Qf(:) = 0d0
            do sp = 1, N
                Qf(:) = Qf(:) + Q(:, jfp, kfp, sp, ic)*Lmat(ifp, sp)
            end do
            if (ifp == 1) Qf(:) = Qf(:) + frdQ(:, jfp, kfp, 1, ic)
            if (ifp == N + 1) Qf(:) = Qf(:) + frdQ(:, jfp, kfp, 2, ic)
            Qvfk(:, jfp, kfp, ifp, ic) = Qf(:)
        end do
        end do
        end do
    end do

end subroutine fr_fill_Qvf
