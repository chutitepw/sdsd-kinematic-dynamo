SUBROUTINE compresid

    use setup3d

    IMPLICIT NONE
    include 'mpif.h'
    integer :: is, js, ks, ic, rfp
    double precision, dimension(numv) :: dFpsi, dGeta, dHbeta
    double precision, dimension(numv) :: dFvpsi, dGveta, dHvbeta
    double precision :: divB, psi, Bx, By, Bz, ux, uy, uz
    double precision :: dpsidx, dpsidy, dpsidz, divV, c_h

    if (ischeme == 1) then
        ! flux reconstruction (g_DG) + BR2
        call fr_compresid
        return
    end if

    call compflux

    !$acc  parallel loop collapse(4) private(dFpsi,dFvpsi,dGeta,dGveta,dHbeta,dHvbeta) &
    !$acc& present(resid,Jac,Mmat,F1,G2,H3,Fv1,Gv2,Hv3,Q,nablaQs,preUsp)
    do ic = 1, NCELL

        ! need to find the flux derivatives at each solution pt

        do ks = 1, N
        do js = 1, N
        do is = 1, N

            ! compute the dFdpsi derivative
            dFpsi(1:numv) = 0.d0
            dFvpsi(1:numv) = 0.d0
            do rfp = 1, N + 1
                dFpsi(1:numv) = dFpsi(1:numv) + F1(1:numv, rfp, js, ks, ic)*Mmat(rfp, is)
                dFvpsi(1:numv) = dFvpsi(1:numv) + Fv1(1:numv, rfp, js, ks, ic)*Mmat(rfp, is)
            end do

            ! compute the dGdeta derivative
            dGeta(1:numv) = 0.d0
            dGveta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dGeta(1:numv) = dGeta(1:numv) + G2(1:numv, is, rfp, ks, ic)*Mmat(rfp, js)
                dGveta(1:numv) = dGveta(1:numv) + Gv2(1:numv, is, rfp, ks, ic)*Mmat(rfp, js)
            end do

            ! compute the dHdbeta derivative
            dHbeta(1:numv) = 0.d0
            dHvbeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dHbeta(1:numv) = dHbeta(1:numv) + H3(1:numv, is, js, rfp, ic)*Mmat(rfp, ks)
                dHvbeta(1:numv) = dHvbeta(1:numv) + Hv3(1:numv, is, js, rfp, ic)*Mmat(rfp, ks)
            end do

            ! initialize the residual, as everything is subtracted or added to it
            resid(:, is, js, ks, ic) = 0d0

            ! inviscid part of residual
            resid(1:numv, is, js, ks, ic) = resid(1:numv, is, js, ks, ic) &
                                            - (dFpsi(1:numv) + dGeta(1:numv) + dHbeta(1:numv))

            ! Adjust for viscous
            resid(1:numv, is, js, ks, ic) = resid(1:numv, is, js, ks, ic) &
                                            + (dFvpsi(1:numv) + dGveta(1:numv) + dHvbeta(1:numv))

            ! Bring residual back to the physical domain
            resid(1:numv, is, js, ks, ic) = resid(1:numv, is, js, ks, ic)/Jac(is, js, ks, ic)



            ! Calculate the source term
            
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

            resid(4, is, js, ks, ic) = resid(4, is, js, ks, ic) - alpha*psi
            resid(4, is, js, ks, ic) = resid(4, is, js, ks, ic) - (dpsidx*ux + dpsidy*uy + dpsidz*uz)
            
        end do
        end do
        end do

    end do

END SUBROUTINE compresid

subroutine getdivV

    use setup3d
    implicit none
    include 'mpif.h'

    integer :: is, js, ks, ic, rfp
    double precision :: nablaV(3, 3)
    double precision, dimension(3) :: dVSxi, dVSeta, dVSbeta

    !$acc  parallel loop collapse(4) private(dVSxi,dVSeta,dVSbeta,nablaV) &
    !$acc& present(S1,S2,S3,preUifp,preUjfp,preUkfp,divVsp,Mmat,Jac)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            dVSxi(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSxi(1:3) = dVSxi(1:3) + preUifp(1:3, rfp, js, ks, ic) &
                             *Mmat(rfp, is)*S1(1, 1, rfp, js, ks, ic)
                !xi_x
            end do

            dVSeta(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSeta(1:3) = dVSeta(1:3) + preUjfp(1:3, is, rfp, ks, ic) &
                              *Mmat(rfp, js)*S2(2, 1, is, rfp, ks, ic)
                !eta_x
            end do

            dVSbeta(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSbeta(1:3) = dVSbeta(1:3) + preUkfp(1:3, is, js, rfp, ic) &
                               *Mmat(rfp, ks)*S3(3, 1, is, js, rfp, ic)
                !beta_x
            end do

            nablaV(1:3, 1) = (dVSxi(1:3) + dVSeta(1:3) + dVSbeta(1:3))/Jac(is, js, ks, ic)

            !###################################################################
            dVSxi(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSxi(1:3) = dVSxi(1:3) + preUifp(1:3, rfp, js, ks, ic) &
                             *Mmat(rfp, is)*S1(1, 2, rfp, js, ks, ic)
                !xi_y
            end do

            dVSeta(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSeta(1:3) = dVSeta(1:3) + preUjfp(1:3, is, rfp, ks, ic) &
                              *Mmat(rfp, js)*S2(2, 2, is, rfp, ks, ic)
                !eta_y
            end do

            dVSbeta(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSbeta(1:3) = dVSbeta(1:3) + preUkfp(1:3, is, js, rfp, ic) &
                               *Mmat(rfp, ks)*S3(3, 2, is, js, rfp, ic)
                !beta_y
            end do

            nablaV(1:3, 2) = (dVSxi(1:3) + dVSeta(1:3) + dVSbeta(1:3))/Jac(is, js, ks, ic)

            !###################################################################
            dVSxi(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSxi(1:3) = dVSxi(1:3) + preUifp(1:3, rfp, js, ks, ic) &
                             *Mmat(rfp, is)*S1(1, 3, rfp, js, ks, ic)
                !xi_z
            end do

            dVSeta(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSeta(1:3) = dVSeta(1:3) + preUjfp(1:3, is, rfp, ks, ic) &
                              *Mmat(rfp, js)*S2(2, 3, is, rfp, ks, ic)
                !eta_z
            end do

            dVSbeta(1:3) = 0.d0
            do rfp = 1, N + 1
                dVSbeta(1:3) = dVSbeta(1:3) + preUkfp(1:3, is, js, rfp, ic) &
                               *Mmat(rfp, ks)*S3(3, 3, is, js, rfp, ic)
                !beta_z
            end do

            nablaV(1:3, 3) = (dVSxi(1:3) + dVSeta(1:3) + dVSbeta(1:3))/Jac(is, js, ks, ic)

            divVsp(is, js, ks, ic) = nablaV(1, 1) + nablaV(2, 2) + nablaV(3, 3)

        end do
        end do
        end do
    end do

end subroutine getdivV

