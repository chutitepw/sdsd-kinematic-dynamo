subroutine BMR_init_rand

    use setup3d
    implicit none
    include 'mpif.h'

    ! integer, intent(inout) :: numpert
    ! double precision, intent(inout) :: BMRperturbation, rtpci
    integer :: ii, peak_ind
    double precision :: z(6), deltaT

    if (rank .eq. 0) then
        call random_seed
        call random_number(z)
    end if
    call MPI_BCAST(z, 6, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERROR)

    deltaT_total = 0.0d0
    deltaT_total_NH = 0d0
    deltaT_total_SH = 0d0

    !Random Time Delay Parameters for SpotMaker PDF
!    t_p = 15.0d0
!    t_s = 20.0d0
    sigmaBMR = sqrt((2.0d0/3.0d0)*(log(t_s) - log(t_p)))
    muBMR = log(t_p) + sigmaBMR**2
    pdfLength = ceiling(300d0*86400d0/dt) !300 is number of days we want to use for pdf model
    allocate (pdelta(pdfLength))
    allocate (probIND(pdfLength))

    do ii = 1, pdfLength
        deltaT = ii*dt/86400d0
        pdelta(ii) = (1d0/(deltaT*sigmaBMR*sqrt(2d0*pi)))*exp(-((log(deltaT) - muBMR)**2)/(2d0*sigmaBMR**2))*dt/86400d0
    end do

    peak_ind = maxloc(pdelta, dim=1)

    z(1) = z(1)*(1d0/(t_p*sigmaBMR*sqrt(2d0*pi)))*exp(-((log(t_p) - muBMR)**2)/(2d0*sigmaBMR**2))*dt/86400d0
    if (z(2) .le. 0.395493580473d0) then
        probIND = minloc(pdelta(1:peak_ind), mask=(pdelta >= z(1)))
        deltaT = probIND(1)*dt/86400d0
    elseif (z(2) .gt. 0.395493580473d0) then
        probIND = minloc(pdelta(peak_ind:pdfLength), mask=(pdelta >= z(1)))
        deltaT = probIND(1)*dt/86400d0
    end if
    nextBMR_NH = currentDay + deltaT
    if (rank .eq. 0) print '(a,G0.4,a)', "Next Pert NH: ", nextBMR_NH, ' days'

    z(3) = z(3)*(1d0/(t_p*sigmaBMR*sqrt(2d0*pi)))*exp(-((log(t_p) - muBMR)**2)/(2d0*sigmaBMR**2))*dt/86400d0
    if (z(4) .le. 0.395493580473d0) then
        probIND = minloc(pdelta(1:peak_ind), mask=(pdelta >= z(3)))
        deltaT = probIND(1)*dt/86400d0
    elseif (z(4) .gt. 0.395493580473d0) then
        probIND = minloc(pdelta(peak_ind:pdfLength), mask=(pdelta >= z(3)))
        deltaT = probIND(1)*dt/86400d0
    end if
    nextBMR_SH = currentDay + deltaT
    if (rank .eq. 0) print '(a,G0.4,a)', "Next Pert SH: ", nextBMR_SH, ' days'

    ! Originally, we put a perturbation down in the initialization, but I think it is better
    ! if we only start making them when the domain is ready
    numpertNH = 0
    numpertSH = 0
    numpert = 0
    allocate (BMRperturbation(numpert, 5)) !(perturbation #, property[rho, theta, phi, velrad0, emergence day])
    !$acc enter data create(BMRperturbation)

    allocate (rtpci(numpert, 3)) !(perturbation #, [rho, theta, phi])
    !$acc enter data create(rtpci)

    ! BMRperturbation(1, 1) = 0.7d0*ROUTLET
    ! BMRperturbation(1, 2) = (90.0d0 - 35.0d0*(2.0d0*z(5) - 1.0d0))*pi/180.0d0
    ! BMRperturbation(1, 3) = 360.0d0*z(6)*pi/180.0d0 - pi
    ! BMRperturbation(1, 4) = (5d0*pi/180d0)*(0.7d0*ROUTLET)
    ! BMRperturbation(1, 5) = currentDay

    ! rtpci(1, 1:3) = BMRperturbation(1, 1:3)

    !$acc update device(BMRperturbation, rtpci)

    if (placementType .eq. 3) then
        call get_valid_randPos(0.72d0,40d0)
    end if

end subroutine BMR_init_rand

subroutine BMR_rand
    use setup3d
    implicit none
    include 'mpif.h'

    ! integer, intent(inout) :: numpert
    ! double precision, intent(inout) :: BMRperturbation, rtpci

    double precision, allocatable, dimension(:, :) :: BMRperturbationTEMP, rtpciTEMP
    double precision :: z(8)
    double precision :: CdeltaT_NH, CdeltaT_SH
    double precision :: deltaT, totalAvg, avgNH, avgSH
    integer :: i, peak_ind, newPertfh, pertTimefh, skip_pert
    double precision :: RTPuse(3)

    if (rank .eq. 0) then
        call random_number(z)
    end if
    call MPI_BCAST(z, 8, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERROR)

    peak_ind = maxloc(pdelta, dim=1)

    if (rank .eq. 0) then
        open (newunit=newPertfh, file='newPerturbations.out', position='append')
        open (newunit=pertTimefh, file='pickPertTime.out', position='append')
    end if

    if (currentDay .ge. nextBMR_NH) then
        call get_Bphimax_NH(0.72d0,40d0)

        z(3) = z(3)*(1d0/(t_p*sigmaBMR*sqrt(2d0*pi)))*exp(-((log(t_p) - muBMR)**2)/(2d0*sigmaBMR**2))*dt/86400d0
        if (z(4) .le. 0.395493580473d0) then
            probIND = minloc(pdelta(1:peak_ind), mask=(pdelta >= z(3)))
            deltaT = probIND(1)*dt/86400d0
        elseif (z(4) .gt. 0.395493580473d0) then
            probIND = minloc(pdelta(peak_ind:pdfLength), mask=(pdelta >= z(3)))
            deltaT = probIND(1)*dt/86400d0
        end if
        nextBMR_NH = currentDay + deltaT

        if (Bphi_max_NH_global .gt. BphiL_pertcenter) then

            RTPuse(:) = 0d0
            if (placementType .eq. 1) then
                RTPuse(1) = 0.7d0*ROUTLET
                RTPuse(2) = (90.0d0 - 35.0d0*z(1))*pi/180.0d0
                RTPuse(3) = 360.0d0*z(2)*pi/180.0d0 - pi
            else if (placementType .eq. 2) then
                call pick_NH_RTP(RTPuse,0.72d0,40d0)
            else if (placementType .eq. 3) then
                call pick_NH_rand(RTPuse)
            end if
            
            if (RTPuse(1) .gt. 0d0) then

                ! check to make sure perturbations aren't being placed on top of one another
                skip_pert = 0
                do i = 1, numpert
                    if (BMRperturbation(i,1) .lt. ROUTLET) then
                        if (abs(RTPuse(2) - BMRperturbation(i,2)) .lt. 5d0*pi/180d0) then
                            if (abs(sin(RTPuse(3)) - sin(BMRperturbation(i,3))) .lt. sin(1.5d0*5d0*pi/180d0) .and. abs(cos(RTPuse(3)) - cos(BMRperturbation(i,3))) .lt. 1d0-cos(1.5d0*5d0*pi/180d0)) then
                                skip_pert = 1
                                if (rank .eq. 0) then
                                    print "(a)", "Skipping"
                                    print "(a)", "New Perturbation Position"
                                    print "(4(a,G0.4))", "Theta: ", RTPuse(2), "    Phi: ", RTPuse(3), "    sin(Phi): ", sin(RTPuse(3)), "    cos(Phi): ", cos(RTPuse(3))
                                    print "(a)", "Old Perturbation Position"
                                    print "(4(a,G0.4))", "Theta: ", BMRperturbation(i,2), "    Phi: ", BMRperturbation(i,3), "    sin(Phi): ", sin(BMRperturbation(i,3)), "    cos(Phi): ", cos(BMRperturbation(i,3))
                                    print *
                                end if
                                exit
                            end if
                        end if
                    end if
                end do

                if (skip_pert .ne. 1) then
                    ! !   (perturbation #, property[rho, theta, phi, velrad0, emergence day])
                    allocate (BMRperturbationTEMP(numpert + 1, 5))
                    BMRperturbationTEMP(1:numpert, 1:5) = BMRperturbation(1:numpert, 1:5)
                    BMRperturbationTEMP(numpert + 1, 1) = 0.7d0*ROUTLET
                    BMRperturbationTEMP(numpert + 1, 2) = RTPuse(2)
                    BMRperturbationTEMP(numpert + 1, 3) = RTPuse(3)
                    BMRperturbationTEMP(numpert + 1, 4) = (5d0*pi/180d0)*(0.7d0*ROUTLET)
                    BMRperturbationTEMP(numpert + 1, 5) = currentDay

                    !$acc exit data delete(BMRperturbation)
                    call move_alloc(BMRperturbationTEMP, BMRperturbation)
                    !$acc enter data create(BMRperturbation)
                    !$acc update device(BMRperturbation)

                    allocate (rtpciTEMP(numpert + 1, 3))
                    rtpciTEMP(1:numpert, 1:3) = rtpci(1:numpert, 1:3)
                    rtpciTEMP(numpert + 1, 1:3) = BMRperturbation(numpert + 1, 1:3)
                    !$acc exit data delete(rtpci)
                    call move_alloc(rtpciTEMP, rtpci)
                    !$acc enter data create(rtpci)
                    !$acc update device(rtpci)
                    numpert = numpert + 1
                    numpertNH = numpertNH + 1

                    if (rank .eq. 0) then
                        print '(a,i0)', "New Pert in NH: ", numpert
                        PRINT '(a,G0.8)', "Time: ", BMRperturbation(numpert, 5)
                        PRINT '(3(a,G0.4),a)', "Pert Lat: ", -(BMRperturbation(numpert, 2)*180d0/pi - 90d0), &
                            " deg North    T: ", BMRperturbation(numpert, 2), &
                            " rad (", BMRperturbation(numpert, 2)*180d0/pi, " deg)"
                        PRINT '(3(a,G0.4),a)', "Pert Lon: ", BMRperturbation(numpert, 3)*180d0/pi + 180d0, &
                            " deg          P: ", BMRperturbation(numpert, 3), &
                            " rad (", BMRperturbation(numpert, 3)*180d0/pi, " deg)"
                        print *

                        write (newPertfh, '(i8,4X,G0.16,4X,i5,2(4X,G0.8))') iter, currentDay, numpert, &
                            BMRperturbation(numpert, 2)*180d0/pi, BMRperturbation(numpert, 3)*180d0/pi
                    end if

                    deltaT_total = deltaT_total + deltaT
                    deltaT_total_NH = deltaT_total_NH + deltaT
                end if
            end if
        end if

        if (rank .eq. 0) then
            print '(a,G0.8)', "Next Pert in NH: ", nextBMR_NH
            print *

            if (numpert .lt. 1) then
                totalAvg = 0
            else
                totalAvg = deltaT_total/numpert
            end if
            if (numpertNH .lt. 1) then
                avgNH = 0
            else
                avgNH = deltaT_total_NH/numpertNH
            end if
            if (numpertSH .lt. 1) then
                avgSH = 0
            else
                avgSH = deltaT_total_SH/numpertSH
            end if
            write (pertTimefh, '(i8,4X,G0.16,4(4X,G0.8),3(4X,i5),3(4X,G0.8))') iter, currentDay, nextBMR_NH, nextBMR_SH, &
                Bphi_max_NH_global, Bphi_max_SH_global, numpert, numpertNH, numpertSH, totalAvg, avgNH, avgSH
        end if
    end if

    if (currentDay .ge. nextBMR_SH) then
        call get_Bphimax_SH(0.72d0,40d0)

        z(7) = z(7)*(1d0/(t_p*sigmaBMR*sqrt(2d0*pi)))*exp(-((log(t_p) - muBMR)**2)/(2d0*sigmaBMR**2))*dt/86400d0
        if (z(8) .le. 0.395493580473d0) then
            probIND = minloc(pdelta(1:peak_ind), mask=(pdelta >= z(7)))
            deltaT = probIND(1)*dt/86400d0
        elseif (z(8) .gt. 0.395493580473d0) then
            probIND = minloc(pdelta(peak_ind:pdfLength), mask=(pdelta >= z(7)))
            deltaT = probIND(1)*dt/86400d0
        end if
        nextBMR_SH = currentDay + deltaT

        if (Bphi_max_SH_global .gt. BphiL_pertcenter) then

            RTPuse(:) = 0d0
            if (placementType .eq. 1) then
                RTPuse(1) = 0.7d0*ROUTLET
                RTPuse(2) = (90.0d0 + 35.0d0*z(5))*pi/180.0d0
                RTPuse(3) = 360.0d0*z(6)*pi/180.0d0 - pi
            else if (placementType .eq. 2) then
                call pick_SH_RTP(RTPuse,0.72d0,40d0)
            else if (placementType .eq. 3) then
                call pick_SH_rand(RTPuse)
            end if

            if (RTPuse(1) .gt. 0d0) then

                ! check to make sure perturbations aren't being placed on top of one another
                skip_pert = 0
                do i = 1, numpert
                    if (BMRperturbation(i,1) .lt. ROUTLET) then
                        if (abs(RTPuse(2) - BMRperturbation(i,2)) .lt. 5d0*pi/180d0) then
                            if (abs(sin(RTPuse(3)) - sin(BMRperturbation(i,3))) .lt. sin(1.5d0*5d0*pi/180d0) .and. abs(cos(RTPuse(3)) - cos(BMRperturbation(i,3))) .lt. 1d0-cos(1.5d0*5d0*pi/180d0)) then
                                skip_pert = 1
                                if (rank .eq. 0) then
                                    print "(a)", "Skipping"
                                    print "(a)", "New Perturbation Position"
                                    print "(4(a,G0.4))", "Theta: ", RTPuse(2), "    Phi: ", RTPuse(3), "    sin(Phi): ", sin(RTPuse(3)), "    cos(Phi): ", cos(RTPuse(3))
                                    print "(a)", "Old Perturbation Position"
                                    print "(4(a,G0.4))", "Theta: ", BMRperturbation(i,2), "    Phi: ", BMRperturbation(i,3), "    sin(Phi): ", sin(BMRperturbation(i,3)), "    cos(Phi): ", cos(BMRperturbation(i,3))
                                    print *
                                end if
                                exit
                            end if
                        end if
                    end if
                end do

                if (skip_pert .ne. 1) then
                    ! !   (perturbation #, property[rho, theta, phi, velrad0, emergence day])
                    allocate (BMRperturbationTEMP(numpert + 1, 5))
                    BMRperturbationTEMP(1:numpert, 1:5) = BMRperturbation(1:numpert, 1:5)
                    BMRperturbationTEMP(numpert + 1, 1) = 0.7d0*ROUTLET
                    BMRperturbationTEMP(numpert + 1, 2) = RTPuse(2)
                    BMRperturbationTEMP(numpert + 1, 3) = RTPuse(3)
                    BMRperturbationTEMP(numpert + 1, 4) = (5d0*pi/180d0)*(0.7d0*ROUTLET)
                    BMRperturbationTEMP(numpert + 1, 5) = currentDay

                    !$acc exit data delete(BMRperturbation)
                    call move_alloc(BMRperturbationTEMP, BMRperturbation)
                    !$acc enter data create(BMRperturbation)
                    !$acc update device(BMRperturbation)

                    allocate (rtpciTEMP(numpert + 1, 3))
                    rtpciTEMP(1:numpert, 1:3) = rtpci(1:numpert, 1:3)
                    rtpciTEMP(numpert + 1, 1:3) = BMRperturbation(numpert + 1, 1:3)
                    !$acc exit data delete(rtpci)
                    call move_alloc(rtpciTEMP, rtpci)
                    !$acc enter data create(rtpci)
                    !$acc update device(rtpci)
                    numpert = numpert + 1
                    numpertSH = numpertSH + 1

                    if (rank .eq. 0) then
                        print '(a,i0)', "New Pert in SH: ", numpert
                        PRINT '(a,G0.8)', "Time: ", BMRperturbation(numpert, 5)
                        PRINT '(3(a,G0.4),a)', "Pert Lat: ", (BMRperturbation(numpert, 2)*180d0/pi - 90d0), &
                            " deg South    T: ", BMRperturbation(numpert, 2), &
                            " rad (", BMRperturbation(numpert, 2)*180d0/pi, " deg)"
                        PRINT '(3(a,G0.4),a)', "Pert Lon: ", BMRperturbation(numpert, 3)*180d0/pi + 180d0, &
                            " deg          P: ", BMRperturbation(numpert, 3), &
                            " rad (", BMRperturbation(numpert, 3)*180d0/pi, " deg)"
                        print *

                        write (newPertfh, '(i8,4X,G0.16,4X,i5,2(4X,G0.8))') iter, currentDay, numpert, &
                            BMRperturbation(numpert, 2)*180d0/pi, BMRperturbation(numpert, 3)*180d0/pi
                    end if

                    deltaT_total = deltaT_total + deltaT
                    deltaT_total_SH = deltaT_total_SH + deltaT
                end if
            end if
        end if

        if (rank .eq. 0) then
            print '(a,G0.8)', "Next Pert in SH: ", nextBMR_SH
            print *

            if (numpert .lt. 1) then
                totalAvg = 0
            else
                totalAvg = deltaT_total/numpert
            end if
            if (numpertNH .lt. 1) then
                avgNH = 0
            else
                avgNH = deltaT_total_NH/numpertNH
            end if
            if (numpertSH .lt. 1) then
                avgSH = 0
            else
                avgSH = deltaT_total_SH/numpertSH
            end if
            write (pertTimefh, '(i8,4X,G0.16,4(4X,G0.8),3(4X,i5),3(4X,G0.8))') iter, currentDay, nextBMR_NH, nextBMR_SH, &
                Bphi_max_NH_global, Bphi_max_SH_global, numpert, numpertNH, numpertSH, totalAvg, avgNH, avgSH
        end if
    end if

    if (rank .eq. 0) then
        if (numpert .ne. 0) then
            print '(3(a,i0,4X))', "Total Pert: ", numpert, "Pert in NH: ", numpertNH, "Pert in SH: ", numpertSH
            print '(3(a,G0.6,4X))', "Average DeltaT: ", deltaT_total/numpert, &
                "Average NH DeltaT: ", deltaT_total_NH/numpertNH, "Average SH DeltaT: ", deltaT_total_SH/numpertSH
        else
            print '(a)', "No Perturbations Yet"
        end if
        ! print *, "Peak Value", pdelta(peak_ind)*86400d0/dt
        print *
        print *

        close (newPertfh)
        close (pertTimefh)
    end if
end subroutine BMR_rand

subroutine get_Bphimax_NH(radcutoff,minlat)
    use setup3d
    implicit NONE
    include 'mpif.h'

    double precision, intent(in) :: radcutoff,minlat
    double precision :: Bphi, Bphi_max_NH
    double precision :: RTP(3), bxx(3), xx(3)
    integer :: ic, is, js, ks
    integer :: bcaster_NH, bcaster_NH_global, NH_loc(4)
    double precision, allocatable, dimension(:, :, :, :, :) :: Bphi_NH_keys

    allocate (Bphi_NH_keys(4, N, N, N, NCELL))
    Bphi_NH_keys = 0d0

    Bphi_max_NH = 0.0d0
    Bphi_max_NH_global = 0.0d0
    RTP_max_NH(1:3) = 0.0d0
    bcaster_NH = 0
    bcaster_NH_global = 0
    !$acc  parallel loop collapse(4) present(XXsolu,Q) private(xx,bxx,RTP) &
    !$acc& reduction(max:Bphi_max_NH) copy(Bphi_NH_keys)
    do ic = 1, NCELL
        do ks = 1, N
            do js = 1, N
                do is = 1, N

                    xx(1) = XXsolu(1, is, js, ks, ic)
                    xx(2) = XXsolu(2, is, js, ks, ic)
                    xx(3) = XXsolu(3, is, js, ks, ic)

                    ! *** convert xx to RTP ***
                    ! calculate radius
                    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                    if (RTP(1) .gt. radcutoff*ROUTLET) cycle           ! we want only points close to the bottom of the CZ
                    ! calculate theta
                    RTP(2) = acos(xx(3)/RTP(1))
                    ! calculate phi
                    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                    if (RTP(2)*180d0/pi .gt. 90d0-minlat .and. RTP(2)*180d0/pi .lt. 90.0d0) then

                        !get Bfield at solution points
                        bxx(1) = Q(1, is, js, ks, ic)
                        bxx(2) = Q(2, is, js, ks, ic)
                        bxx(3) = Q(3, is, js, ks, ic)
                        Bphi = abs(bxx(2)*cos(RTP(3)) - bxx(1)*sin(RTP(3)))

                        if (Bphi .gt. Bphi_max_NH) then
                            Bphi_max_NH = Bphi
                            Bphi_NH_keys(:, is, js, ks, ic) = [Bphi, RTP(1), RTP(2), RTP(3)]
                        end if

                    end if

                end do
            end do
        end do
    end do
    NH_loc(:) = findloc(Bphi_NH_keys(1, :, :, :, :), Bphi_max_NH)

    RTP_max_NH(1:3) = Bphi_NH_keys(2:4, NH_loc(1), NH_loc(2), NH_loc(3), NH_loc(4))

    call MPI_Allreduce(Bphi_max_NH, Bphi_max_NH_global, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERROR)

    if (Bphi_max_NH .ge. Bphi_max_NH_global) then
        bcaster_NH = rank
    end if

    call MPI_Allreduce(bcaster_NH, bcaster_NH_global, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, IERROR)

    call MPI_BCAST(RTP_max_NH, 3, MPI_DOUBLE_PRECISION, bcaster_NH_global, MPI_COMM_WORLD, IERROR)
    !$acc update device(Bphi_max_NH_global,RTP_max_NH)

    if (rank .eq. 0) then
        print *
        print *
        print '(a,G0.8,a)', 'Max NH: ', Bphi_max_NH_global, ' Gauss'
        print '(a,ES11.5,a)', 'Radius: ', RTP_max_NH(1), ' cm'
        print '(3(a,G0.6),a)', 'Lat: ', -(RTP_max_NH(2)*180d0/pi-90d0), ' deg North   &
                Theta: ', RTP_max_NH(2), ' rad (', RTP_max_NH(2)*180d0/pi, ' deg)'
        print '(3(a,G0.6),a)', 'Lon: ', RTP_max_NH(3)*180d0/pi+180d0, ' deg           &
                Phi: ', RTP_max_NH(3), ' rad (', RTP_max_NH(3)*180d0/pi, ' deg)'
        print *
    end if
end subroutine get_Bphimax_NH

subroutine get_Bphimax_SH(radcutoff,maxlat)
    use setup3d
    implicit NONE
    include 'mpif.h'

    double precision, intent(in) :: radcutoff,maxlat
    double precision :: Bphi, Bphi_max_SH
    double precision :: RTP(3), bxx(3), xx(3)
    integer :: ic, is, js, ks
    integer :: bcaster_SH, bcaster_SH_global, SH_loc(4)
    double precision, allocatable, dimension(:, :, :, :, :) :: Bphi_SH_keys

    allocate (Bphi_SH_keys(4, N, N, N, NCELL))
    Bphi_SH_keys = 0d0

    Bphi_max_SH = 0.0d0
    Bphi_max_SH_global = 0.0d0
    RTP_max_SH(1:3) = 0.0d0
    bcaster_SH = 0
    bcaster_SH_global = 0
    !$acc  parallel loop collapse(4) present(XXsolu,Q) private(xx,bxx,RTP) &
    !$acc& reduction(max:Bphi_max_SH) copy(Bphi_SH_keys)
    do ic = 1, NCELL
        do ks = 1, N
            do js = 1, N
                do is = 1, N

                    xx(1) = XXsolu(1, is, js, ks, ic)
                    xx(2) = XXsolu(2, is, js, ks, ic)
                    xx(3) = XXsolu(3, is, js, ks, ic)

                    ! *** convert xx to RTP ***
                    ! calculate radius
                    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                    if (RTP(1) .gt. radcutoff*ROUTLET) cycle           ! we want only points close to the bottom of the CZ
                    ! calculate theta
                    RTP(2) = acos(xx(3)/RTP(1))
                    ! calculate phi
                    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                    if (RTP(2)*180d0/pi .gt. 90.0d0 .and. RTP(2)*180d0/pi .lt. 90d0+maxlat) then

                        !get Bfield at solution points
                        bxx(1) = Q(1, is, js, ks, ic)
                        bxx(2) = Q(2, is, js, ks, ic)
                        bxx(3) = Q(3, is, js, ks, ic)
                        Bphi = abs(bxx(2)*cos(RTP(3)) - bxx(1)*sin(RTP(3)))

                        if (Bphi .gt. Bphi_max_SH) then
                            Bphi_max_SH = Bphi
                            Bphi_SH_keys(:, is, js, ks, ic) = [Bphi, RTP(1), RTP(2), RTP(3)]
                        end if

                    end if

                end do
            end do
        end do
    end do
    SH_loc(:) = findloc(Bphi_SH_keys(1, :, :, :, :), Bphi_max_SH)

    RTP_max_SH(1:3) = Bphi_SH_keys(2:4, SH_loc(1), SH_loc(2), SH_loc(3), SH_loc(4))

    call MPI_Allreduce(Bphi_max_SH, Bphi_max_SH_global, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, IERROR)

    if (Bphi_max_SH .ge. Bphi_max_SH_global) then
        bcaster_SH = rank
    end if

    call MPI_Allreduce(bcaster_SH, bcaster_SH_global, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, IERROR)

    call MPI_BCAST(RTP_max_SH, 3, MPI_DOUBLE_PRECISION, bcaster_SH_global, MPI_COMM_WORLD, IERROR)
    !$acc update device(Bphi_max_SH_global,RTP_max_SH)

    if (rank .eq. 0) then
        print *
        print *
        print '(a,G0.8,a)', 'Max SH: ', Bphi_max_SH_global, ' Gauss'
        print '(a,ES11.5,a)', 'Radius: ', RTP_max_SH(1), ' cm'
        print '(3(a,G0.6),a)', 'Lat: ', (RTP_max_SH(2)*180d0/pi-90d0), ' deg South   &
                Theta: ', RTP_max_SH(2), ' rad (', RTP_max_SH(2)*180d0/pi, ' deg)'
        print '(3(a,G0.6),a)', 'Lon: ', RTP_max_SH(3)*180d0/pi+180d0, ' deg           &
                Phi: ', RTP_max_SH(3), ' rad (', RTP_max_SH(3)*180d0/pi, ' deg)'
        print *
    end if
end subroutine get_Bphimax_SH

subroutine pick_NH_RTP(RTPuse,radcutoff,minlat)

    use setup3d
    implicit none
    include 'mpif.h'

    double precision, intent(in) :: radcutoff, minlat
    double precision, intent(out) :: RTPuse(3)
    double precision :: z(NPROC)
    double precision :: Bphi, tempRTP(3)
    double precision :: RTP(3), bxx(3), xx(3)
    integer :: ic, is, js, ks, RTPloc(4), randproc, icount, randindex, badproc(NPROC + 1), proc_count
    double precision, allocatable, dimension(:, :, :, :, :) :: Bphi_NH_keys

    allocate (Bphi_NH_keys(4, N, N, N, NCELL))
    Bphi_NH_keys = 0d0

    !$acc  parallel loop collapse(4) present(XXsolu,Q) private(xx,bxx,RTP) copy(Bphi_NH_keys)
    do ic = 1, NCELL
        do ks = 1, N
            do js = 1, N
                do is = 1, N

                    xx(1) = XXsolu(1, is, js, ks, ic)
                    xx(2) = XXsolu(2, is, js, ks, ic)
                    xx(3) = XXsolu(3, is, js, ks, ic)

                    ! *** convert xx to RTP ***
                    ! calculate radius
                    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                    if (RTP(1) .gt. radcutoff*ROUTLET) cycle           ! we want only points close to the bottom of the CZ
                    ! calculate theta
                    RTP(2) = acos(xx(3)/RTP(1))
                    ! calculate phi
                    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                    !get Bfield at solution points
                    bxx(1) = Q(1, is, js, ks, ic)
                    bxx(2) = Q(2, is, js, ks, ic)
                    bxx(3) = Q(3, is, js, ks, ic)

                    Bphi = abs(bxx(2)*cos(RTP(3)) - bxx(1)*sin(RTP(3)))

                    if (RTP(2)*180d0/pi .gt. 90d0-minlat .and. RTP(2)*180d0/pi .lt. 90.0d0 .and. Bphi .gt. Bphi_max_NH_global/2d0 .and. Bphi .lt. BphiH_pertcenter) then

                        Bphi_NH_keys(1, is, js, ks, ic) = Bphi
                        Bphi_NH_keys(2:4, is, js, ks, ic) = RTP(1:3)

                    end if

                end do
            end do
        end do
    end do

    ! RTPloc = maxloc(Bphi_NH_keys(1,:,:,:,:))
    ! Bphi = Bphi_NH_keys(1,RTPloc(1),RTPloc(2),RTPloc(3),RTPloc(4))
    ! tempRTP(1:3) = Bphi_NH_keys(2:4,RTPloc(1),RTPloc(2),RTPloc(3),RTPloc(4))

    icount = count(Bphi_NH_keys(1, :, :, :, :) .gt. 0d0)
    call random_number(z)
    randindex = floor(z(rank + 1)*icount)
    ! print '(a,i0,a,i0,a,G0.12,a,i0)', 'rank: ', rank, ' randindex: ', randindex, ' z: ', z(rank+1), ' icount: ', icount
    icount = 0
    cellLoop: do ic = 1, NCELL
        do ks = 1, N
            do js = 1, N
                do is = 1, N
                    if (Bphi_NH_keys(1, is, js, ks, ic) .gt. 0d0) then
                        if (icount == randindex) then
                            Bphi = Bphi_NH_keys(1, is, js, ks, ic)
                            tempRTP(1:3) = Bphi_NH_keys(2:4, is, js, ks, ic)
                            exit cellLoop
                        end if
                        icount = icount + 1
                    end if
                end do
            end do
        end do
    end do cellLoop

    CALL MPI_BARRIER(MPI_COMM_WORLD, IERROR)

    badproc(:) = 0
    badproc(nproc + 1) = 1
pc: do icount = 1, NPROC + 1

        if (rank .eq. 0) then
            call random_number(z)
        end if
        call MPI_BCAST(z, NPROC, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERROR)
        randproc = floor(z(1)*NPROC)

        proc_count = 0
        do while (badproc(randproc + 1) == 1)
            proc_count = proc_count + 1
            if (randproc .ge. nproc) then
                randproc = 0
            else
                randproc = randproc + 1
            end if

            if (proc_count .gt. nproc) then
                RTPuse = 0d0
                exit pc
            end if
        end do
        if (rank .eq. randproc) then
            RTPuse = tempRTP
        else
            RTPuse = 0d0
        end if
        call MPI_BCAST(RTPuse, 3, MPI_DOUBLE_PRECISION, randproc, MPI_COMM_WORLD, IERROR)

        if (RTPuse(1) .gt. 0d0) then
            exit
        else
            badproc(randproc + 1) = 1
        end if

        if (icount == NPROC + 1) then
            ! no processors are acceptable
            print *
            print *, "error in pick_NH_RTP"
            print *, "rank: ", rank, "RTP(1): ", RTPuse(1)
            CALL MPI_FINALIZE(IERROR)
            stop
        end if

    end do pc

    ! print *, 'randproc: ', randproc

end subroutine pick_NH_RTP

subroutine pick_SH_RTP(RTPuse,radcutoff,maxlat)

    use setup3d
    implicit none
    include 'mpif.h'

    double precision, intent(in) :: radcutoff, maxlat
    double precision, intent(out) :: RTPuse(3)
    double precision :: z(NPROC)
    double precision :: Bphi, tempRTP(3)
    double precision :: RTP(3), bxx(3), xx(3)
    integer :: ic, is, js, ks, RTPloc(4), randproc, icount, randindex, badproc(NPROC + 1), proc_count
    double precision, allocatable, dimension(:, :, :, :, :) :: Bphi_SH_keys

    allocate (Bphi_SH_keys(4, N, N, N, NCELL))
    Bphi_SH_keys = 0d0
    
    !$acc  parallel loop collapse(4) present(XXsolu,Q) private(xx,bxx,RTP) copy(Bphi_SH_keys)
    do ic = 1, NCELL
        do ks = 1, N
            do js = 1, N
                do is = 1, N

                    xx(1) = XXsolu(1, is, js, ks, ic)
                    xx(2) = XXsolu(2, is, js, ks, ic)
                    xx(3) = XXsolu(3, is, js, ks, ic)

                    ! *** convert xx to RTP ***
                    ! calculate radius
                    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                    if (RTP(1) .gt. radcutoff*ROUTLET) cycle           ! we want only points close to the bottom of the CZ
                    ! calculate theta
                    RTP(2) = acos(xx(3)/RTP(1))
                    ! calculate phi
                    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                    !get Bfield at solution points
                    bxx(1) = Q(1, is, js, ks, ic)
                    bxx(2) = Q(2, is, js, ks, ic)
                    bxx(3) = Q(3, is, js, ks, ic)

                    Bphi = abs(bxx(2)*cos(RTP(3)) - bxx(1)*sin(RTP(3)))

                    if (RTP(2)*180d0/pi .gt. 90.0d0 .and. RTP(2)*180d0/pi .lt. 90d0+maxlat .and. Bphi .gt. Bphi_max_SH_global/2d0 .and. Bphi .lt. BphiH_pertcenter) then

                        Bphi_SH_keys(1, is, js, ks, ic) = Bphi
                        Bphi_SH_keys(2:4, is, js, ks, ic) = RTP(1:3)

                    end if

                end do
            end do
        end do
    end do

    ! RTPloc = maxloc(Bphi_SH_keys(1,:,:,:,:))
    ! Bphi = Bphi_SH_keys(1,RTPloc(1),RTPloc(2),RTPloc(3),RTPloc(4))
    ! tempRTP(1:3) = Bphi_SH_keys(2:4,RTPloc(1),RTPloc(2),RTPloc(3),RTPloc(4))

    icount = count(Bphi_SH_keys(1, :, :, :, :) .gt. 0d0)
    call random_number(z)
    randindex = floor(z(rank + 1)*icount)
    ! print '(a,i0,a,i0,a,G0.12,a,i0)', 'rank: ', rank, ' randindex: ', randindex, ' z: ', z(rank+1), ' icount: ', icount
    icount = 0
    cellLoop: do ic = 1, NCELL
        do ks = 1, N
            do js = 1, N
                do is = 1, N
                    if (Bphi_SH_keys(1, is, js, ks, ic) .gt. 0d0) then
                        if (icount == randindex) then
                            Bphi = Bphi_SH_keys(1, is, js, ks, ic)
                            tempRTP(1:3) = Bphi_SH_keys(2:4, is, js, ks, ic)
                            exit cellLoop
                        end if
                        icount = icount + 1
                    end if
                end do
            end do
        end do
    end do cellLoop

    CALL MPI_BARRIER(MPI_COMM_WORLD, IERROR)

    badproc(:) = 0
    badproc(nproc + 1) = 1
pc: do icount = 1, NPROC + 1

        if (rank .eq. 0) then
            call random_number(z)
        end if
        call MPI_BCAST(z, NPROC, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERROR)
        randproc = floor(z(1)*NPROC)

        proc_count = 0
        do while (badproc(randproc + 1) == 1)
            proc_count = proc_count + 1
            if (randproc .ge. nproc) then
                randproc = 0
            else
                randproc = randproc + 1
            end if

            if (proc_count .gt. nproc) then
                RTPuse = 0d0
                exit pc
            end if
        end do
        if (rank .eq. randproc) then
            RTPuse = tempRTP
        else
            RTPuse = 0d0
        end if
        call MPI_BCAST(RTPuse, 3, MPI_DOUBLE_PRECISION, randproc, MPI_COMM_WORLD, IERROR)

        if (RTPuse(1) .gt. 0d0) then
            exit
        else
            badproc(randproc + 1) = 1
        end if

        if (icount == NPROC + 1) then
            ! no processors are acceptable
            print *
            print *, "error in pick_NH_RTP"
            print *, "rank: ", rank, "RTP(1): ", RTPuse(1)
            CALL MPI_FINALIZE(IERROR)
            stop
        end if

    end do pc

    ! print *, 'randproc: ', randproc

end subroutine pick_SH_RTP

subroutine get_valid_randPos(radcutoff,latbnd)

    use setup3d
    implicit none
    include 'mpif.h'
    
    double precision, intent(in) :: radcutoff, latbnd

    integer :: ic, is, js, ks, validproc

    double precision, dimension(3) :: xx, RTP

    !$acc update host(XXsolu)

    allocate(valid_randPos_NH(N, N, N, NCELL)); valid_randPos_NH = 0
    allocate(valid_randPos_SH(N, N, N, NCELL)); valid_randPos_SH = 0
    
    do ic = 1, NCELL
        do ks = 1, N
            do js = 1, N
                do is = 1, N

                    xx(:) = XXsolu(:, is, js, ks, ic)

                    RTP(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                    if (RTP(1) .gt. radcutoff*ROUTLET) cycle           ! we want only points close to the bottom of the CZ
                    RTP(2) = acos(xx(3)/RTP(1))
                    RTP(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                    if (RTP(2)*180d0/pi .gt. 90d0-latbnd .and. RTP(2)*180d0/pi .lt. 90.0d0) then
                        
                        valid_randPos_NH(is,js,ks,ic) = 1

                    end if

                    if (RTP(2)*180d0/pi .gt. 90.0d0 .and. RTP(2)*180d0/pi .lt. 90d0+latbnd) then

                        valid_randPos_SH(is,js,ks,ic) = 1

                    end if

                end do
            end do
        end do
    end do

    valid_points_NH = count(valid_randPos_NH .ne. 0)
    valid_points_SH = count(valid_randPos_SH .ne. 0)

    ! print *
    ! print '(3(a,i0))', 'rank: ', rank, '    points NH: ', valid_points_NH, '    points SH: ', valid_points_SH
    ! print *

    allocate(valid_proc_NH(NPROC))
    allocate(valid_proc_SH(NPROC))

    validproc = 0
    if (valid_points_NH .ne. 0) validproc = 1

    call MPI_Allgather(validproc, 1, MPI_INTEGER, valid_proc_NH, 1, MPI_INTEGER, MPI_COMM_WORLD, IERROR)

    validproc = 0
    if (valid_points_SH .ne. 0) validproc = 1

    call MPI_Allgather(validproc, 1, MPI_INTEGER, valid_proc_SH, 1, MPI_INTEGER, MPI_COMM_WORLD, IERROR)

    ! if (rank .eq. 0) then

    !     print *, 'valid_proc_NH: ', valid_proc_NH
    !     print *, 'valid_proc_SH: ', valid_proc_SH

    ! end if
    

end subroutine get_valid_randPos

subroutine pick_NH_rand(RTPuse)

    use setup3d
    implicit none
    include 'mpif.h'

    double precision, intent(out) :: RTPuse(3)
    
    double precision :: z(2), xx(3), bxx(3), bphi
    integer :: ic, is, js, ks, iproc
    integer :: numValidProc

    integer :: randproc,randpos
    integer :: irandproc,irandpos

    numValidProc = count(valid_proc_NH .ne. 0)

    if (rank .eq. 0) then
        call random_number(z)
    end if
    call MPI_BCAST(z, 2, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERROR)

    randproc = floor(z(1)*(numValidProc-1))
    randpos = floor(z(2)*valid_points_NH)

    irandproc = 0
    do iproc = 1, NPROC
        if (valid_proc_NH(iproc) .ne. 0) then
            if (irandproc .eq. randproc) then
                irandproc = iproc - 1
                exit
            end if
            irandproc = irandproc + 1
        end if
    end do

    !$acc update host(Q)
    if (rank .eq. irandproc) then
        irandpos = 0
        cellLoop: do ic = 1, NCELL
            do ks = 1, N
                do js = 1, N
                    do is = 1, N
                        if (valid_randPos_NH(is, js, ks, ic) .ne. 0) then
                            if (irandpos == randpos) then
                                
                                xx(:) = XXsolu(:, is, js, ks, ic)

                                !get Bfield at solution points
                                bxx(1) = Q(1, is, js, ks, ic)
                                bxx(2) = Q(2, is, js, ks, ic)
                                bxx(3) = Q(3, is, js, ks, ic)

                                RTPuse(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                                RTPuse(2) = acos(xx(3)/RTPuse(1))
                                RTPuse(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                                Bphi = abs(bxx(2)*cos(RTPuse(3)) - bxx(1)*sin(RTPuse(3)))

                                if (Bphi .gt. Bphi_max_NH_global/2d0 .and. Bphi .lt. BphiH_pertcenter) then

                                    RTPuse(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                                    RTPuse(2) = acos(xx(3)/RTPuse(1))
                                    RTPuse(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                                else
                                    
                                    RTPuse(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                                    RTPuse(2) = acos(xx(3)/RTPuse(1))
                                    RTPuse(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                                    RTPuse(1) = 0d0     ! signal that a perturbation should not be made
                                end if

                                exit cellLoop
                            end if
                            irandpos = irandpos + 1
                        end if
                    end do
                end do
            end do
        end do cellLoop
    end if

    call MPI_BCAST(RTPuse, 3, MPI_DOUBLE_PRECISION, irandproc, MPI_COMM_WORLD, IERROR)


end subroutine pick_NH_rand

subroutine pick_SH_rand(RTPuse)

    use setup3d
    implicit none
    include 'mpif.h'

    double precision, intent(out) :: RTPuse(3)
    
    double precision :: z(2), xx(3), bxx(3), bphi
    integer :: ic, is, js, ks, iproc
    integer :: numValidProc

    integer :: randproc,randpos
    integer :: irandproc,irandpos

    numValidProc = count(valid_proc_SH .ne. 0)

    if (rank .eq. 0) then
        call random_number(z)
    end if
    call MPI_BCAST(z, 2, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, IERROR)

    randproc = floor(z(1)*numValidProc)
    randpos = floor(z(2)*valid_points_SH)

    irandproc = 0
    do iproc = 1, NPROC
        if (valid_proc_SH(iproc) .ne. 0) then
            if (irandproc .eq. randproc) then
                irandproc = iproc - 1
                exit
            end if
            irandproc = irandproc + 1
        end if
    end do

    !$acc update host(Q)
    if (rank .eq. irandproc) then
        irandpos = 0
        cellLoop: do ic = 1, NCELL
            do ks = 1, N
                do js = 1, N
                    do is = 1, N
                        if (valid_randPos_SH(is, js, ks, ic) .ne. 0) then
                            if (irandpos == randpos) then
                                
                                xx(:) = XXsolu(:, is, js, ks, ic)

                                !get Bfield at solution points
                                bxx(1) = Q(1, is, js, ks, ic)
                                bxx(2) = Q(2, is, js, ks, ic)
                                bxx(3) = Q(3, is, js, ks, ic)

                                RTPuse(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                                RTPuse(2) = acos(xx(3)/RTPuse(1))
                                RTPuse(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                                Bphi = abs(bxx(2)*cos(RTPuse(3)) - bxx(1)*sin(RTPuse(3)))

                                if (Bphi .gt. Bphi_max_SH_global/2d0 .and. Bphi .lt. BphiH_pertcenter) then

                                    RTPuse(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                                    RTPuse(2) = acos(xx(3)/RTPuse(1))
                                    RTPuse(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                                else
                                    
                                    RTPuse(1) = sqrt(xx(1)**2 + xx(2)**2 + xx(3)**2)
                                    RTPuse(2) = acos(xx(3)/RTPuse(1))
                                    RTPuse(3) = sign(1d0, xx(2))*acos(xx(1)/sqrt(xx(1)**2 + xx(2)**2))

                                    RTPuse(1) = 0d0     ! signal that a perturbation should not be made
                                end if

                                exit cellLoop
                            end if
                            irandpos = irandpos + 1
                        end if
                    end do
                end do
            end do
        end do cellLoop
    end if

    call MPI_BCAST(RTPuse, 3, MPI_DOUBLE_PRECISION, irandproc, MPI_COMM_WORLD, IERROR)


end subroutine pick_SH_rand

! subroutine BMR_init

!     use setup3d
!     implicit none
!     include 'mpif.h'

!     integer :: i
!     integer :: date, NMBR, numInBMR
!     double precision :: CarrLon, AREA, locDay, EmDay, MaxArea, polDeg
!     character(32) :: LOCATION, Zclass, LonExt, MagType

!     integer :: fh, rc

!     open (fh, file=SpotDataFile, iostat=rc)
!     if (rc .ne. 0) then
!         write (*, *) "ERROR: Spot data file does not exist"
!         write (*, *) "    Didn't find: ", SpotDataFile
!         CALL abort()
!     end if

!     numpert = 0
!     do
!         numpert = numpert + 1
!         read (fh, *, iostat=rc)
!         if (rc .ne. 0) exit
!     end do
!     rewind (fh, iostat=rc)
!     read (fh, *)

!     numpert = numpert-2

!     allocate (BMRperturbation(numpert, 5))
!     !   (perturbation #, property[rho, theta, phi, velrad0, emergence day])
!     !$acc enter data create(BMRperturbation)

!     do i = 1, numpert
!         read (fh, *, iostat=rc) date, NMBR, LOCATION, CarrLon, AREA, Zclass, LonExt, &
!             numInBMR, MagType, locDay, EmDay, MaxArea

!         BMRperturbation(i, 1) = 0.7d0*ROUTLET

!         read(LOCATION(2:3), *) polDeg
!         if (LOCATION(1:1) == 'N') then
!             BMRperturbation(i, 2) = (-polDeg + 90d0)*pi/180d0
!         else if (LOCATION(1:1) == 'S') then
!             BMRperturbation(i, 2) = (polDeg + 90d0)*pi/180d0
!         end if

!         BMRperturbation(i, 3) = CarrLon*pi/180d0

!         BMRperturbation(i, 4) = (5d0*pi/180d0)*(0.7d0*ROUTLET)

!         BMRperturbation(i, 5) = EmDay
!         if (abs(locDay-EmDay) .gt. 10d0) then
!             print*, "Saved time is not close to emergence day"
!         end if

!     end do
!     close(fh)

!     !!** uncomment if specified spots are desired - make sure to comment file reading **
!     !numpert = 2

!     !allocate(BMRperturbation(numpert,5))
!     !!   (perturbation #, property[rho, theta, phi, velrad0, emergence day])
!     !!$acc enter data create(BMRperturbation)

!     !BMRperturbation(1,1) = 0.7d0*ROUTLET
!     !BMRperturbation(1,2) = (-30d0 + 90d0)*pi/180d0
!     !BMRperturbation(1,3) = 0d0
!     !BMRperturbation(1,4) = (5d0*pi/180d0)*(0.7d0*ROUTLET)
!     !BMRperturbation(1,5) = 0d0

!     !BMRperturbation(2,1) = 0.7d0*ROUTLET
!     !BMRperturbation(2,2) = (-10d0 + 90d0)*pi/180d0
!     !BMRperturbation(2,3) = 0d0
!     !BMRperturbation(2,4) = (5d0*pi/180d0)*(0.7d0*ROUTLET)
!     !BMRperturbation(2,5) = 0d0

!     allocate(rtpci(numpert,3))
!     !   (perturbation #, [rho, theta, phi])
!     !$acc enter data create(rtpci)

!     do i = 1,numpert
!         rtpci(i,1:3) = BMRperturbation(i,1:3)
!     end do

!     !$acc update device(BMRperturbation, rtpci)

! end subroutine BMR_init
