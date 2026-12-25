subroutine divB_solu2flux
    use setup3d
    implicit none

    integer :: ic, is, js, ks, ifp, jfp, kfp, sp
    double precision :: divB, divBf

    !$acc parallel loop collapse(4) present(divBs,nablaQs)
    do ic = 1, NCELL
        do ks = 1, N
        do js = 1, N
        do is = 1, N
            divBs(is, js, ks, ic) = (nablaQs(1, 1, is, js, ks, ic) + &
                                     nablaQs(2, 2, is, js, ks, ic) + &
                                     nablaQs(3, 3, is, js, ks, ic))
        end do
        end do
        end do
    end do

    !$acc parallel loop collapse(4) present(divBs,Lmat,divBfi) async(1)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 1, N
        do ifp = 1, N + 1
            divBf = 0.d0
            do sp = 1, N
                divB = divBs(sp, jfp, kfp, ic)
                divBf = divBf + divB*Lmat(ifp, sp)
            end do
            divBfi(ifp, jfp, kfp, ic) = divBf
        end do
        end do
        end do
    end do

    !$acc parallel loop collapse(4) present(divBs,Lmat,divBfj) async(2)
    do ic = 1, NCELL
        do kfp = 1, N
        do jfp = 1, N + 1
        do ifp = 1, N
            divBf = 0.d0
            do sp = 1, N
                divB = divBs(ifp, sp, kfp, ic)
                divBf = divBf + divB*Lmat(jfp, sp)
            end do
            divBfj(ifp, jfp, kfp, ic) = divBf
        end do
        end do
        end do
    end do

    !$acc parallel loop collapse(4) present(divBs,Lmat,divBfk) async(3)
    do ic = 1, NCELL
        do kfp = 1, N + 1
        do jfp = 1, N
        do ifp = 1, N
            divBf = 0.d0
            do sp = 1, N
                divB = divBs(ifp, jfp, sp, ic)
                divBf = divBf + divB*Lmat(kfp, sp)
            end do
            divBfk(ifp, jfp, kfp, ic) = divBf
        end do
        end do
        end do
    end do
    !$acc wait

end subroutine divB_solu2flux
