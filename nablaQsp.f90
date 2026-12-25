SUBROUTINE nablaQsp
    !GET NABLAQ AT THE SOLUTION POINTS

    use setup3d
    implicit none
    include 'mpif.h'

    integer :: is, js, ks, ic, rfp
    double precision, dimension(numv) :: dQSxi, dQSeta, dQSbeta

    !$acc  parallel loop collapse(4) private(dQSxi, dQSeta, dQSbeta) &
    !$acc& present(S1,S2,S3,Qvfi,Qvfj,Qvfk,nablaQs,Mmat,Jac)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            dQSxi(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSxi(1:numv) = dQSxi(1:numv) + Qvfi(1:numv, rfp, js, ks, ic) &
                                *Mmat(rfp, is)*S1(1, 1, rfp, js, ks, ic)
                !ksi_x
            end do

            dQSeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSeta(1:numv) = dQSeta(1:numv) + Qvfj(1:numv, is, rfp, ks, ic) &
                                 *Mmat(rfp, js)*S2(2, 1, is, rfp, ks, ic)
                !eta_x
            end do

            dQSbeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSbeta(1:numv) = dQSbeta(1:numv) + Qvfk(1:numv, is, js, rfp, ic) &
                                  *Mmat(rfp, ks)*S3(3, 1, is, js, rfp, ic)
                !beta_x
            end do

            nablaQs(1:numv, 1, is, js, ks, ic) = (dQSxi(1:numv) + dQSeta(1:numv) &
                                                  + dQSbeta(1:numv))/Jac(is, js, ks, ic)

            !###################################################################
            dQSxi(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSxi(1:numv) = dQSxi(1:numv) + Qvfi(1:numv, rfp, js, ks, ic) &
                                *Mmat(rfp, is)*S1(1, 2, rfp, js, ks, ic)
                !ksi_y
            end do

            dQSeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSeta(1:numv) = dQSeta(1:numv) + Qvfj(1:numv, is, rfp, ks, ic) &
                                 *Mmat(rfp, js)*S2(2, 2, is, rfp, ks, ic)
                !eta_y
            end do

            dQSbeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSbeta(1:numv) = dQSbeta(1:numv) + Qvfk(1:numv, is, js, rfp, ic) &
                                  *Mmat(rfp, ks)*S3(3, 2, is, js, rfp, ic)
                !beta_y
            end do

            nablaQs(1:numv, 2, is, js, ks, ic) = (dQSxi(1:numv) + dQSeta(1:numv) &
                                                  + dQSbeta(1:numv))/Jac(is, js, ks, ic)

            !###################################################################
            dQSxi(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSxi(1:numv) = dQSxi(1:numv) + Qvfi(1:numv, rfp, js, ks, ic) &
                                *Mmat(rfp, is)*S1(1, 3, rfp, js, ks, ic)
                !ksi_z
            end do

            dQSeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSeta(1:numv) = dQSeta(1:numv) + Qvfj(1:numv, is, rfp, ks, ic) &
                                 *Mmat(rfp, js)*S2(2, 3, is, rfp, ks, ic)
                !eta_z
            end do

            dQSbeta(1:numv) = 0.d0
            do rfp = 1, N + 1
                dQSbeta(1:numv) = dQSbeta(1:numv) + Qvfk(1:numv, is, js, rfp, ic) &
                                  *Mmat(rfp, ks)*S3(3, 3, is, js, rfp, ic)
                !eta_z
            end do

            nablaQs(1:numv, 3, is, js, ks, ic) = (dQSxi(1:numv) + dQSeta(1:numv) &
                                                  + dQSbeta(1:numv))/Jac(is, js, ks, ic)
        end do
        end do
        end do
    end do

end subroutine nablaQsp
