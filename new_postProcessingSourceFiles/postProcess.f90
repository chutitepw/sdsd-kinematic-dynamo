program postProcess

    use toolbox_tecplot
    implicit none

    interface
        subroutine radialAvg(loadedFile, repeatedNodes, numlevels, minmax_flag)
            use toolbox_tecplot
            integer, intent(in) :: numlevels, minmax_flag
            type(saveRepeatedNodes), intent(in) :: repeatedNodes
            type(savedata), dimension(:), intent(inout) :: loadedFile
        end subroutine radialAvg
        subroutine longitudeAvg(loadedFile, repeatedNodes, nnoder, rbnd, nnodet, tbnd, minmax_flag)
            use toolbox_tecplot
            type(saveRepeatedNodes), intent(in) :: repeatedNodes
            type(savedata), dimension(:), intent(inout) :: loadedFile
            integer, intent(in) :: nnoder, nnodet, minmax_flag
            real(DP), dimension(2), intent(in) :: rbnd, tbnd
        end subroutine longitudeAvg
    end interface

    type(savedata), allocatable, dimension(:) :: mainLoadedFile

    type(saveRepeatedNodes) :: mainRepeatedNodes

    character(len=32) :: tecFolder
    integer :: radAvg_rnodes, report_minmax
    integer :: lonAvg_rnodes, lonAvg_tnodes
    real(DP) :: lonAvg_tbnd, lonAvg_bbnd

    call read_cmd_args(tecFolder,report_minmax,radAvg_rnodes,lonAvg_rnodes,lonAvg_tnodes,lonAvg_tbnd,lonAvg_bbnd)

    print *

    ! make sure only .plt files are in the directory; code breaks if other files or directories are present
    call getTecplotFiles(trim(tecFolder), -1, mainLoadedFile, report_minmax)

    ! ! assume the grid is the same for all files
    ! mainRepeatedNodes = getRepeatedNodes(mainLoadedFile(1))

    call radialAvg(mainLoadedFile, mainRepeatedNodes, radAvg_rnodes, report_minmax)

    call longitudeAvg(mainLoadedFile, mainRepeatedNodes, &
                      lonAvg_rnodes, [lonAvg_bbnd, lonAvg_tbnd], lonAvg_tnodes, [0d0, PI_DP], report_minmax)

    ! call getmollweide(mainLoadedFile, 695.7d8)

end program postProcess

subroutine radialAvg(loadedFile, repeatedNodes, numlevels, minmax_flag)

    use toolbox_tecplot
    implicit none

    integer, intent(in) :: numlevels, minmax_flag
    type(saveRepeatedNodes), intent(in) :: repeatedNodes
    type(savedata), dimension(:), intent(inout) :: loadedFile

    type newValtype

        real(SP), allocatable, dimension(:) :: r, theta, phi
        real(SP), allocatable, dimension(:) :: Br, Bt, Bp
        real(SP), allocatable, dimension(:) :: Vr, Vt, Vp
        real(SP), allocatable, dimension(:) :: Etor, Epol

        real(SP), allocatable, dimension(:, :) :: ffdata

        integer, allocatable, dimension(:) :: count

    end type newValtype

    type(tecplotFile) :: radAvgd

    integer :: file, numfiles
    character(64), allocatable, dimension(:) :: filenames
    character(64) :: writefilename, writeVarName(2), fmt

    integer, allocatable, dimension(:) :: filetimeOrdered
    integer :: nnoder, nnodez, node, i, j, count, flag
    real(DP), allocatable, dimension(:) :: radii, radiisrt, tempradii
    logical, dimension(:), allocatable :: mk
    real(DP) :: dr, minr, maxr

    type(avgMesh) :: toRadAvg
    type(newValtype), allocatable, dimension(:) :: newVals, rAvgNew

    print"(A)", "Started radial averaging"

    numfiles = size(loadedFile)

    allocate (filetimeOrdered(numfiles))
    filetimeOrdered = 0

    allocate (newVals(numfiles))

    do file = 1, numfiles

        do i = 1, file
            if (filetimeOrdered(i) .eq. 0) then
                filetimeOrdered(i) = file
                cycle
            end if
            if (loadedFile(file)%time .lt. loadedFile(filetimeOrdered(i))%time) then
                do j = numfiles, i, -1
                    filetimeOrdered(j) = filetimeOrdered(j - 1)
                end do
                filetimeOrdered(i) = file
                exit
            end if
        end do

        newVals(file)%r = sqrt(loadedFile(file)%data(1, :)**2 + &
                            loadedFile(file)%data(2, :)**2 + &
                            loadedFile(file)%data(3, :)**2)

        newVals(file)%theta = acos(loadedFile(file)%data(3, :)/newVals(file)%r(:))

        newVals(file)%phi = sign(1e0, loadedFile(file)%data(2, :))*acos(loadedFile(file)%data(1, :)/ &
                                                            sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2))


        newVals(file)%Vr = (loadedFile(file)%data(1, :)*loadedFile(file)%data(4, :) + &
                            loadedFile(file)%data(2, :)*loadedFile(file)%data(5, :) + &
                            loadedFile(file)%data(3, :)*loadedFile(file)%data(6, :))/newVals(file)%r(:)

        newVals(file)%Vt = ((loadedFile(file)%data(1, :)*loadedFile(file)%data(4, :) + &
                             loadedFile(file)%data(2, :)*loadedFile(file)%data(5, :))* &
                            loadedFile(file)%data(3, :) - &
                            (loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2)* &
                            loadedFile(file)%data(6, :))/ &
                           (newVals(file)%r*sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2))

        newVals(file)%Vp = (-loadedFile(file)%data(2, :)*loadedFile(file)%data(4, :) + &
                            loadedFile(file)%data(1, :)*loadedFile(file)%data(5, :))/ &
                           sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2)

        newVals(file)%Br = (loadedFile(file)%data(1, :)*loadedFile(file)%data(7, :) + &
                            loadedFile(file)%data(2, :)*loadedFile(file)%data(8, :) + &
                            loadedFile(file)%data(3, :)*loadedFile(file)%data(9, :))/newVals(file)%r(:)

        newVals(file)%Bt = ((loadedFile(file)%data(1, :)*loadedFile(file)%data(7, :) + &
                             loadedFile(file)%data(2, :)*loadedFile(file)%data(8, :))* &
                            loadedFile(file)%data(3, :) - &
                            (loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2)* &
                            loadedFile(file)%data(9, :))/ &
                           (newVals(file)%r*sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2))

        newVals(file)%Bp = (-loadedFile(file)%data(2, :)*loadedFile(file)%data(7, :) + &
                            loadedFile(file)%data(1, :)*loadedFile(file)%data(8, :))/ &
                           sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2)

        newVals(file)%Etor = newVals(file)%Bp**2/(8d0*PI_DP)
        newVals(file)%Epol = (newVals(file)%Br**2 + newVals(file)%Bt**2)/(8d0*PI_DP)

    end do

    ! if (loadedFile(filetimeOrdered(numfiles))%time .eq. 0d0) loadedFile(filetimeOrdered(numfiles))%time = 25d0

    nnoder = numlevels
    allocate(tempradii(nnoder))

    minr = minval(newVals(1)%r)
    maxr = maxval(newVals(1)%r)
    dr = (maxr-minr)/real(nnoder-1,kind=DP)

    do node = 1, nnoder
        tempradii(node) = minr + real(node-1,kind=DP)*dr
    end do

    allocate (radii(nnoder))
    radii(1:nnoder) = tempradii(1:nnoder)

    ! sort radii into radiisrt
    allocate (radiisrt(nnoder))
    allocate (mk(nnoder))
    mk = .true.

    DO i = 1, nnoder
        radiisrt(i) = MINVAL(radii, mk)
        mk(MINLOC(radii, mk)) = .FALSE.
    END DO

    ! radially average values
    allocate (rAvgNew(numfiles))
    do file = 1, numfiles
        allocate (rAvgNew(file)%Br(nnoder))
        allocate (rAvgNew(file)%Bt(nnoder))
        allocate (rAvgNew(file)%Bp(nnoder))
        allocate (rAvgNew(file)%Vr(nnoder))
        allocate (rAvgNew(file)%Vt(nnoder))
        allocate (rAvgNew(file)%Vp(nnoder))
        allocate (rAvgNew(file)%Etor(nnoder))
        allocate (rAvgNew(file)%Epol(nnoder))
        allocate (rAvgNew(file)%ffdata(4:size(loadedFile(1)%data(:, 1)), nnoder))
        allocate (rAvgNew(file)%count(nnoder))

        rAvgNew(file)%Br = 0d0
        rAvgNew(file)%Bt = 0d0
        rAvgNew(file)%Bp = 0d0
        rAvgNew(file)%Vr = 0d0
        rAvgNew(file)%Vt = 0d0
        rAvgNew(file)%Vp = 0d0
        rAvgNew(file)%Etor = 0d0
        rAvgNew(file)%Epol = 0d0
        rAvgNew(file)%ffdata = 0d0
        rAvgNew(file)%count = 0
    end do

    do file = 1, numfiles
        do node = 1, loadedFile(file)%numnode
            if (allocated(repeatedNodes%repnod)) then
                flag = 0
                do j = 1, repeatedNodes%numrepnod
                    if (repeatedNodes%repnod(j) .eq. node) then
                        flag = 1
                        exit
                    end if
                end do
                if (flag .ne. 0) cycle
            end if
            do i = 1, nnoder
                if (abs(newVals(file)%r(node) - radiisrt(i)) .lt. dr) then
                    rAvgNew(file)%count(i) = rAvgNew(file)%count(i) + 1

                    rAvgNew(file)%ffdata(7:12, i) = rAvgNew(file)%ffdata(7:12, i) + &
                                                    loadedFile(file)%data(7:12, node)
                    rAvgNew(file)%Br(i) = rAvgNew(file)%Br(i) + newVals(file)%Br(node)
                    rAvgNew(file)%Bt(i) = rAvgNew(file)%Bt(i) + newVals(file)%Bt(node)
                    rAvgNew(file)%Bp(i) = rAvgNew(file)%Bp(i) + newVals(file)%Bp(node)
                    rAvgNew(file)%Vr(i) = rAvgNew(file)%Vr(i) + newVals(file)%Vr(node)
                    rAvgNew(file)%Vt(i) = rAvgNew(file)%Vt(i) + newVals(file)%Vt(node)
                    rAvgNew(file)%Vp(i) = rAvgNew(file)%Vp(i) + newVals(file)%Vp(node)
                    rAvgNew(file)%Etor(i) = rAvgNew(file)%Etor(i) + newVals(file)%Etor(node)
                    rAvgNew(file)%Epol(i) = rAvgNew(file)%Epol(i) + newVals(file)%Epol(node)

                    exit
                else
                    cycle
                end if
            end do
            if (i .gt. nnoder) then
                print *, "radiisrt: ", radiisrt(:)
                print *
                print *, "r: ", newVals(file)%r(node)
                stop "radius not found in radii"
            end if
        end do

        do i = 1, nnoder
            rAvgNew(file)%ffdata(7:12, i) = rAvgNew(file)%ffdata(7:12, i)/ &
                                            real(rAvgNew(file)%count(i), kind=DP)
            rAvgNew(file)%Br(i) = rAvgNew(file)%Br(i)/real(rAvgNew(file)%count(i), kind=DP)
            rAvgNew(file)%Bt(i) = rAvgNew(file)%Bt(i)/real(rAvgNew(file)%count(i), kind=DP)
            rAvgNew(file)%Bp(i) = rAvgNew(file)%Bp(i)/real(rAvgNew(file)%count(i), kind=DP)
            rAvgNew(file)%Vr(i) = rAvgNew(file)%Vr(i)/real(rAvgNew(file)%count(i), kind=DP)
            rAvgNew(file)%Vt(i) = rAvgNew(file)%Vt(i)/real(rAvgNew(file)%count(i), kind=DP)
            rAvgNew(file)%Vp(i) = rAvgNew(file)%Vp(i)/real(rAvgNew(file)%count(i), kind=DP)
            rAvgNew(file)%Etor(i) = rAvgNew(file)%Etor(i)/real(rAvgNew(file)%count(i), kind=DP)
            rAvgNew(file)%Epol(i) = rAvgNew(file)%Epol(i)/real(rAvgNew(file)%count(i), kind=DP)
        end do

        print"(2A)", "    Finished finding average values for ", trim(loadedFile(file)%filename)

    end do

    radAvgd%fh = 18
    radAvgd%filename = './new_postProcess/radialAveraged.plt'
    radAvgd%title = '20x40N3'
    radAvgd%filetype = 0
    radAvgd%nvar = 15
    allocate (radAvgd%variables(radAvgd%nvar))
    allocate (radAvgd%zone(1))
    allocate (radAvgd%zone(1)%minmax(radAvgd%nvar, 2))
    allocate (radAvgd%zone(1)%varShare(radAvgd%nvar))
    write (writeVarName(1), "(A,I0,A,I0,A)") "Time / (", int(loadedFile(filetimeOrdered(numfiles))%time), ".", &
        int((loadedFile(filetimeOrdered(numfiles))%time - &
             int(loadedFile(filetimeOrdered(numfiles))%time))*1e3), " Days)"
    write (writeVarName(2), "(A,I0,A,I0,A)") "Radius / (", int(radiisrt(nnoder)/1d8), ".", &
        int((radiisrt(nnoder)/1d8 - int(radiisrt(nnoder)/1d8))*1e3), " x 10^8 cm)"
    
    ! Nessecary for Paraview
    radAvgd%variables(:) = [character(32) :: &
        "X", "Y", "Vr", "Vt", "Vp", "Bx", "By", "Bz", &
        "Br", "Bt", "Bp", "Etor", "Epol", "B^2/2", "DivB"]

    !! Okay for Tecplot
    ! radAvgd%variables(:) = [character(32) :: &
    !                         trim(writeVarName(1)), trim(writeVarName(2)), &
    !                         "Vr", "Vt", "Vp", "Bx", "By", "Bz", &
    !                         "Br", "Bt", "Bp", "Etor", "Epol", "B^2/2", "DivB"]

    ! radAvgd%zone(1)%title = 'SDSD Radially Averaged'    ! Okay for Tecplot, but Paraview should be in more detail
    write (radAvgd%zone(1)%title, "(A,I0,A,I0,A,I0,A,I0,A)") "SDSD Radially Averaged (X: Time / (", &
            int(loadedFile(filetimeOrdered(numfiles))%time), ".", &
            int((loadedFile(filetimeOrdered(numfiles))%time - &
            int(loadedFile(filetimeOrdered(numfiles))%time))*1e3), " Days), Y: Radius / (", &
            int(radiisrt(nnoder)/1d8), ".", &
            int((radiisrt(nnoder)/1d8 - int(radiisrt(nnoder)/1d8))*1e3), " x 10^8 cm))"
    radAvgd%zone(1)%color = -1
    radAvgd%zone(1)%conShare = -1
    radAvgd%zone(1)%hasPassiveVar = 0
    radAvgd%zone(1)%hasVarShare = 0
    radAvgd%zone(1)%prec = 1
    radAvgd%zone(1)%strandid = -1
    radAvgd%zone(1)%time = -1d0
    radAvgd%zone(1)%varShare(:) = 0
    radAvgd%zone(1)%type = 0

    radAvgd%zone(1)%Imax = numfiles
    radAvgd%zone(1)%Jmax = nnoder
    radAvgd%zone(1)%Kmax = 1

    allocate (toRadAvg%r(nnoder), toRadAvg%theta(numfiles))
    allocate (toRadAvg%x(nnoder, numfiles), toRadAvg%y(nnoder, numfiles))
    toRadAvg%dr = (radiisrt(nnoder) - radiisrt(1))/real(nnoder - 1, kind=DP)

    do i = 1, nnoder
        toRadAvg%r(i) = radiisrt(1) + real(i - 1, kind=DP)*toRadAvg%dr
    end do

    do i = 1, numfiles
        file = filetimeOrdered(i)
        toRadAvg%theta(i) = loadedFile(file)%time
    end do

    do i = 1, nnoder
        do j = 1, numfiles
            toRadAvg%x(i, j) = toRadAvg%r(i)/radiisrt(nnoder)
            toRadAvg%y(i, j) = toRadAvg%theta(j)/loadedFile(filetimeOrdered(numfiles))%time
        end do
    end do

    allocate (radAvgd%zone(1)%data(radAvgd%nvar, nnoder*numfiles))

    count = 0
    do i = 1, nnoder
        do j = 1, numfiles
            file = filetimeOrdered(j)
            count = count + 1
            radAvgd%zone(1)%data(3, count) = rAvgNew(file)%Vr(i)
            radAvgd%zone(1)%data(4, count) = rAvgNew(file)%Vt(i)
            radAvgd%zone(1)%data(5, count) = rAvgNew(file)%Vp(i)
            radAvgd%zone(1)%data(6:8, count) = rAvgNew(file)%ffdata(7:9, i)
            radAvgd%zone(1)%data(9, count) = rAvgNew(file)%Br(i)
            radAvgd%zone(1)%data(10, count) = rAvgNew(file)%Bt(i)
            radAvgd%zone(1)%data(11, count) = rAvgNew(file)%Bp(i)
            radAvgd%zone(1)%data(12, count) = rAvgNew(file)%Etor(i)
            radAvgd%zone(1)%data(13, count) = rAvgNew(file)%Epol(i)
            radAvgd%zone(1)%data(14:15, count) = rAvgNew(file)%ffdata(11:12, i)
        end do
    end do

    count = 0
    do i = 1, nnoder
        do j = 1, numfiles
            file = filetimeOrdered(j)
            count = count + 1
            radAvgd%zone(1)%data(1, count) = toRadAvg%y(i, j)
            radAvgd%zone(1)%data(2, count) = toRadAvg%x(i, j)
        end do
    end do

    do i = 1, radAvgd%nvar
        radAvgd%zone(1)%minmax(i, 1) = minval(radAvgd%zone(1)%data(i, :))
        radAvgd%zone(1)%minmax(i, 2) = maxval(radAvgd%zone(1)%data(i, :))
        if (minmax_flag == 2 .or. minmax_flag == 3) then
            print "(2a)", "        ", radAvgd%variables(i)
            print "(2(a,G0.8))", "            Min: ", radAvgd%zone(1)%minmax(i, 1), " Max: ", radAvgd%zone(1)%minmax(i, 2)
        end if
    end do

    call writeTecplotFile_plt(radAvgd)

    print "(A)", "Finished radial averaging"
    print *

end subroutine radialAvg

subroutine longitudeAvg(loadedFile, repeatedNodes, nnoder, rbnd, nnodet, tbnd, minmax_flag)

    use toolbox_tecplot
    implicit none

    type(saveRepeatedNodes), intent(in) :: repeatedNodes
    type(savedata), dimension(:), intent(inout) :: loadedFile
    integer, intent(in) :: nnoder, nnodet, minmax_flag
    real(DP), dimension(2), intent(in) :: rbnd, tbnd

    type newValtype

        real(SP), allocatable, dimension(:) :: r, theta, phi
        real(SP), allocatable, dimension(:) :: Br, Bt, Bp
        real(SP), allocatable, dimension(:) :: Vr, Vt, Vp
        real(SP), allocatable, dimension(:) :: Etor, Epol
        real(SP), allocatable, dimension(:) :: currentHelicity

    end type newValtype

    integer, allocatable, dimension(:) :: filetimeOrdered
    type(tecplotFile), allocatable, dimension(:) :: lonAvgd
    type(tecplotFile) :: timeAvgd, butterfly

    integer :: file, numfiles, compfile
    character(64), allocatable, dimension(:) :: filenames
    character(64) :: writefilename, writeVarName(2)

    integer :: count, node, i, j, k
    real(DP), dimension(:, :), allocatable :: minmax_overTime

    type(avgMesh) :: toLonAvg
    type(newValtype) :: newVals

    print"(A)", "Started Longitudinal Averaging"

    toLonAvg = createLonAvgMesh(nnoder, nnodet, rbnd, tbnd)

    numfiles = size(loadedFile)
    compfile = 1

    allocate (lonAvgd(numfiles))
    allocate (filetimeOrdered(numfiles))
    filetimeOrdered = 0

    do file = 1, numfiles

        if (allocated(loadedFile(file)%conn)) compfile = file

        do i = 1, file
            if (filetimeOrdered(i) .eq. 0) then
                filetimeOrdered(i) = file
                cycle
            end if
            if (loadedFile(file)%time .lt. loadedFile(filetimeOrdered(i))%time) then
                do j = numfiles, i, -1
                    filetimeOrdered(j) = filetimeOrdered(j - 1)
                end do
                filetimeOrdered(i) = file
                exit
            end if
        end do

        toLonAvg%repeat = 0

        newVals%r = sqrt(loadedFile(file)%data(1, :)**2 + &
                            loadedFile(file)%data(2, :)**2 + &
                            loadedFile(file)%data(3, :)**2)

        newVals%theta = acos(loadedFile(file)%data(3, :)/newVals%r(:))

        newVals%phi = sign(1e0, loadedFile(file)%data(2, :))*acos(loadedFile(file)%data(1, :)/ &
                                                            sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2))

        newVals%Vr = (loadedFile(file)%data(1, :)*loadedFile(file)%data(4, :) + &
                      loadedFile(file)%data(2, :)*loadedFile(file)%data(5, :) + &
                      loadedFile(file)%data(3, :)*loadedFile(file)%data(6, :))/newVals%r(:)

        newVals%Vt = ((loadedFile(file)%data(1, :)*loadedFile(file)%data(4, :) + &
                       loadedFile(file)%data(2, :)*loadedFile(file)%data(5, :))* &
                      loadedFile(file)%data(3, :) - &
                      (loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2)* &
                      loadedFile(file)%data(6, :))/ &
                     (newVals%r*sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2))

        newVals%Vp = (-loadedFile(file)%data(2, :)*loadedFile(file)%data(4, :) + &
                      loadedFile(file)%data(1, :)*loadedFile(file)%data(5, :))/ &
                     sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2)

        newVals%Br = (loadedFile(file)%data(1, :)*loadedFile(file)%data(7, :) + &
                      loadedFile(file)%data(2, :)*loadedFile(file)%data(8, :) + &
                      loadedFile(file)%data(3, :)*loadedFile(file)%data(9, :))/newVals%r(:)

        newVals%Bt = ((loadedFile(file)%data(1, :)*loadedFile(file)%data(7, :) + &
                       loadedFile(file)%data(2, :)*loadedFile(file)%data(8, :))* &
                      loadedFile(file)%data(3, :) - &
                      (loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2)* &
                      loadedFile(file)%data(9, :))/ &
                     (newVals%r*sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2))

        newVals%Bp = (-loadedFile(file)%data(2, :)*loadedFile(file)%data(7, :) + &
                      loadedFile(file)%data(1, :)*loadedFile(file)%data(8, :))/ &
                     sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2)

        newVals%Etor = newVals%Bp**2/(8d0*PI_DP)
        newVals%Epol = (newVals%Br**2 + newVals%Bt**2)/(8d0*PI_DP)
        newVals%currentHelicity = loadedFile(file)%data(7, :) * loadedFile(file)%data(13, :) + loadedFile(file)%data(8, :) * loadedFile(file)%data(14, :) + loadedFile(file)%data(9, :) * loadedFile(file)%data(15, :)

        lonAvgd(file)%fh = 12
        write (writefilename, "(3A)") './new_postProcess/lonAvg/', &
            loadedFile(file)%filename(index(loadedFile(file)%filename, 'TEC/')+4:index(loadedFile(file)%filename, '.plt')-1), &
            "-lonAvgd.plt"
        lonAvgd(file)%filename = trim(writefilename)
        lonAvgd(file)%title = '20x40N3'
        lonAvgd(file)%filetype = 0
        lonAvgd(file)%nvar = 20
        allocate (lonAvgd(file)%variables(20))
        allocate (lonAvgd(file)%zone(1))
        allocate (lonAvgd(file)%zone(1)%minmax(20, 2))
        lonAvgd(file)%variables(1:3) = [character(8) :: "X", "Z", "Y"]
        lonAvgd(file)%variables(4:6) = [character(8) :: "Vr", "Vt", "Vp"]
        lonAvgd(file)%variables(7:9) = loadedFile(file)%variables(7:9)
        lonAvgd(file)%variables(10:12) = [character(8) :: "Br", "Bt", "Bp"]
        lonAvgd(file)%variables(13:14) = [character(8) :: "Etor", "Epol"]
        lonAvgd(file)%variables(15:16) = loadedFile(file)%variables(11:12)
        lonAvgd(file)%variables(17:19) = loadedFile(file)%variables(13:15)
        lonAvgd(file)%variables(20) = "Current Helicity"

        lonAvgd(file)%zone(1)%title = 'SDSD longitude Averaged'
        lonAvgd(file)%zone(1)%color = -1
        lonAvgd(file)%zone(1)%hasPassiveVar = 0
        lonAvgd(file)%zone(1)%hasVarShare = 0
        lonAvgd(file)%zone(1)%conShare = -1
        lonAvgd(file)%zone(1)%prec = 1
        lonAvgd(file)%zone(1)%strandid = -1
        lonAvgd(file)%zone(1)%time = loadedFile(file)%time
        lonAvgd(file)%zone(1)%type = 0
        lonAvgd(file)%zone(1)%Imax = nnoder
        lonAvgd(file)%zone(1)%Jmax = nnodet
        lonAvgd(file)%zone(1)%Kmax = 1

        allocate (lonAvgd(file)%zone(1)%data(lonAvgd(file)%nvar, nnoder*nnodet))
        lonAvgd(file)%zone(1)%data = 0.0

        do node = 1, loadedFile(file)%numnode
            if (allocated(repeatedNodes%repnod)) then
                i = 0
                do j = 1, repeatedNodes%numrepnod
                    if (repeatedNodes%repnod(j) .eq. node) then
                        i = 1
                        exit
                    end if
                end do
                if (i .ne. 0) cycle
            end if
            do j = 1, nnodet
                if (abs(newVals%theta(node) - toLonAvg%theta(j)) .gt. toLonAvg%dtheta) cycle
                do i = 1, nnoder
                    if (abs(newVals%r(node) - toLonAvg%r(i)) .gt. toLonAvg%dr) cycle

                    count = (j - 1)*nnoder + i
                    toLonAvg%repeat(i, j) = toLonAvg%repeat(i, j) + 1

                    lonAvgd(file)%zone(1)%data(4, count) = lonAvgd(file)%zone(1)%data(4, count) + newVals%Vr(node)
                    lonAvgd(file)%zone(1)%data(5, count) = lonAvgd(file)%zone(1)%data(5, count) + newVals%Vt(node)
                    lonAvgd(file)%zone(1)%data(6, count) = lonAvgd(file)%zone(1)%data(6, count) + newVals%Vp(node)

                    lonAvgd(file)%zone(1)%data(7:9, count) = &
                        lonAvgd(file)%zone(1)%data(7:9, count) + &
                        loadedFile(file)%data(7:9, node)

                    lonAvgd(file)%zone(1)%data(10, count) = lonAvgd(file)%zone(1)%data(10, count) + newVals%Br(node)
                    lonAvgd(file)%zone(1)%data(11, count) = lonAvgd(file)%zone(1)%data(11, count) + newVals%Bt(node)
                    lonAvgd(file)%zone(1)%data(12, count) = lonAvgd(file)%zone(1)%data(12, count) + newVals%Bp(node)

                    lonAvgd(file)%zone(1)%data(13, count) = lonAvgd(file)%zone(1)%data(13, count) + newVals%Etor(node)
                    lonAvgd(file)%zone(1)%data(14, count) = lonAvgd(file)%zone(1)%data(14, count) + newVals%Epol(node)

                    lonAvgd(file)%zone(1)%data(15:19, count) = &
                        lonAvgd(file)%zone(1)%data(15:19, count) + &
                        loadedFile(file)%data(11:15, node)

                    lonAvgd(file)%zone(1)%data(20, count) = lonAvgd(file)%zone(1)%data(20, count) + newVals%currentHelicity(node)

                end do
            end do
        end do

        do j = 1, nnodet
            do i = 1, nnoder
                count = (j - 1)*nnoder + i
                lonAvgd(file)%zone(1)%data(4:lonAvgd(file)%nvar, count) = &
                    lonAvgd(file)%zone(1)%data(4:lonAvgd(file)%nvar, count)/real(toLonAvg%repeat(i, j), kind=DP)
            end do
        end do

        count = 0
        do j = 1, nnodet
            do i = 1, nnoder
                count = count + 1
                lonAvgd(file)%zone(1)%data(1, count) = real(toLonAvg%x(i, j), kind=SP)
                lonAvgd(file)%zone(1)%data(2, count) = real(toLonAvg%y(i, j), kind=SP)
                lonAvgd(file)%zone(1)%data(3, count) = real(0, kind=SP)
            end do
        end do

        if (file .eq. 1) then
            ! variable to store the min and the max over all files
            allocate (minmax_overTime(lonAvgd(file)%nvar, 2)); minmax_overTime = 0d0
        end if
        do i = 1, lonAvgd(file)%nvar
            lonAvgd(file)%zone(1)%minmax(i, 1) = minval(lonAvgd(file)%zone(1)%data(i, :))
            lonAvgd(file)%zone(1)%minmax(i, 2) = maxval(lonAvgd(file)%zone(1)%data(i, :))

            if (lonAvgd(file)%zone(1)%minmax(i, 1) .lt. minmax_overTime(i, 1)) minmax_overTime(i, 1) = lonAvgd(file)%zone(1)%minmax(i, 1)
            if (lonAvgd(file)%zone(1)%minmax(i, 2) .gt. minmax_overTime(i, 2)) minmax_overTime(i, 2) = lonAvgd(file)%zone(1)%minmax(i, 2)
        end do

        call writeTecplotFile_plt(lonAvgd(file))

        print"(2A)", "    Longitudinally averaged ", trim(loadedFile(file)%filename)

        if (minmax_flag == 3) then
            do i = 1, lonAvgd(file)%nvar
                print "(2a)", "        ", lonAvgd(file)%variables(i)
                print "(2(a,G0.8))", "            Min: ", lonAvgd(file)%zone(1)%minmax(i, 1), " Max: ", lonAvgd(file)%zone(1)%minmax(i, 2)
            end do
        end if
    end do

    if (minmax_flag == 2) then
        do i = 1, lonAvgd(1)%nvar
            print "(2a)", "        ", lonAvgd(1)%variables(i)
            print "(2(a,G0.8))", "            Min: ", minmax_overTime(i, 1), " Max: ", minmax_overTime(i, 2)
        end do
    end if

    ! if (loadedFile(filetimeOrdered(numfiles))%time .eq. 0d0) loadedFile(filetimeOrdered(numfiles))%time = 25d0

    print"(A)", "    Started time averaging"
    timeAvgd = lonAvgd(1)

    timeAvgd%fh = 42
    timeAvgd%filename = './new_postProcess/longitudeTimeAveraged.plt'
    timeAvgd%zone(1)%title = 'SDSD Longitude Time Averaged'

    timeAvgd%zone(1)%data = 0e0
    timeAvgd%zone(1)%data(1:3, :) = lonAvgd(1)%zone(1)%data(1:3, :)

    do file = 1, numfiles
        count = 0
        do node = 1, nnoder*nnodet
            count = count + 1

            timeAvgd%zone(1)%data(4:timeAvgd%nvar, count) = &
                timeAvgd%zone(1)%data(4:timeAvgd%nvar, count) + &
                lonAvgd(file)%zone(1)%data(4:timeAvgd%nvar, count)

        end do
    end do

    timeAvgd%zone(1)%data(4:timeAvgd%nvar, :) = timeAvgd%zone(1)%data(4:timeAvgd%nvar, :)/real(numfiles, kind=SP)

    do i = 1, timeAvgd%nvar
        timeAvgd%zone(1)%minmax(i, 1) = minval(timeAvgd%zone(1)%data(i, :))
        timeAvgd%zone(1)%minmax(i, 2) = maxval(timeAvgd%zone(1)%data(i, :))
        if (minmax_flag == 2 .or. minmax_flag == 3) then
            print "(2a)", "        ", timeAvgd%variables(i)
            print "(2(a,G0.8))", "            Min: ", timeAvgd%zone(1)%minmax(i, 1), " Max: ", timeAvgd%zone(1)%minmax(i, 2)
        end if
    end do

    call writeTecplotFile_plt(timeAvgd)

    print"(A)", "    Finished time averaging"

    print"(A)", "    Started creating butterfly diagram"

    butterfly%fh = 53
    butterfly%filename = './new_postProcess/butterfly.plt'
    butterfly%filetype = 0
    butterfly%title = '20x40N3'
    butterfly%nvar = 20
    allocate (butterfly%variables(butterfly%nvar))

    write (writeVarName(1), "(A,I0,A,I0,A)") "Time / (", int(loadedFile(filetimeOrdered(numfiles))%time), ".", &
        int((loadedFile(filetimeOrdered(numfiles))%time - &
             int(loadedFile(filetimeOrdered(numfiles))%time))*1e3), " Days)"
    write (writeVarName(2), "(A,I0,A,I0,A)") "Radius / (", int(toLonAvg%r(nnoder)/1d8), ".", &
        int((toLonAvg%r(nnoder)/1d8 - int(toLonAvg%r(nnoder)/1d8))*1e3), " x 10^8 cm)"

    !! Okay for Tecplot, not Paraview
    ! butterfly%variables(1:3) = [character(32) :: trim(writeVarName(1)), 'Latitude / (180.0 deg)', trim(writeVarName(2))]

    ! Necessary for Paraview
    butterfly%variables(1:3) = [character(32) :: "X", "Y", "Z"]
    
    butterfly%variables(4:6) = [character(8) :: "Vr", "Vt", "Vp"]
    butterfly%variables(7:9) = loadedFile(1)%variables(7:9)
    butterfly%variables(10:12) = [character(8) :: "Br", "Bt", "Bp"]
    butterfly%variables(13:14) = [character(8) :: "Etor", "Epol"]
    butterfly%variables(15:16) = loadedFile(1)%variables(11:12)
    butterfly%variables(17:19) = loadedFile(1)%variables(13:15)
    butterfly%variables(20) = "Current Helicity"

    allocate (butterfly%zone(1))
    allocate (butterfly%zone(1)%minmax(butterfly%nvar, 2))
    allocate (butterfly%zone(1)%varShare(butterfly%nvar))

    ! butterfly%zone(1)%title = 'SDSD Butterfly Diagram'  ! Okay for Tecplot but Paraview should have more detail
    write (butterfly%zone(1)%title, "(A,I0,A,I0,A,I0,A,I0,A)") "SDSD Butterfly Diagram (X: Time / (", &
            int(loadedFile(filetimeOrdered(numfiles))%time), ".", &
            int((loadedFile(filetimeOrdered(numfiles))%time - &
            int(loadedFile(filetimeOrdered(numfiles))%time))*1e3), " Days), Y: Latitude / (180.0 deg), Z: Radius / (", &
            int(toLonAvg%r(nnoder)/1d8), ".", &
            int((toLonAvg%r(nnoder)/1d8 - int(toLonAvg%r(nnoder)/1d8))*1e3), " x 10^8 cm))"

    butterfly%zone(1)%color = -1
    butterfly%zone(1)%conShare = -1
    butterfly%zone(1)%hasPassiveVar = 0
    butterfly%zone(1)%hasVarShare = 0
    butterfly%zone(1)%strandid = -1
    butterfly%zone(1)%time = 0d0
    butterfly%zone(1)%prec = 1
    butterfly%zone(1)%varShare(:) = 0

    butterfly%zone(1)%type = 0
    butterfly%zone(1)%Imax = numfiles
    butterfly%zone(1)%Jmax = nnodet
    butterfly%zone(1)%Kmax = nnoder

    allocate (butterfly%zone(1)%data(butterfly%nvar, numfiles*nnodet*nnoder))

    count = 0
    do i = 1, nnoder
        do j = 1, nnodet
            do k = 1, numfiles
                file = filetimeOrdered(k)
                count = count + 1

                butterfly%zone(1)%data(1, count) = lonAvgd(file)%zone(1)%time/loadedFile(filetimeOrdered(numfiles))%time
                butterfly%zone(1)%data(2, count) = -(toLonAvg%theta(j)/PI_DP - 0.5d0)
                butterfly%zone(1)%data(3, count) = toLonAvg%r(i)/toLonAvg%r(nnoder)

            end do
        end do
    end do

    count = 0
    do i = 1, nnoder
        do j = 1, nnodet
            do k = 1, numfiles
                file = filetimeOrdered(k)
                count = count + 1

              butterfly%zone(1)%data(4:butterfly%nvar, count) = lonAvgd(file)%zone(1)%data(4:lonAvgd(file)%nvar, (j - 1)*nnoder + i)

            end do
        end do
    end do

    do i = 1, butterfly%nvar
        butterfly%zone(1)%minmax(i, 1) = minval(butterfly%zone(1)%data(i, :))
        butterfly%zone(1)%minmax(i, 2) = maxval(butterfly%zone(1)%data(i, :))
        if (minmax_flag == 2 .or. minmax_flag == 3) then
            print "(2a)", "        ", butterfly%variables(i)
            print "(2(a,G0.8))", "            Min: ", butterfly%zone(1)%minmax(i, 1), " Max: ", butterfly%zone(1)%minmax(i, 2)
        end if
    end do

    call writeTecplotFile_plt(butterfly)

    print"(A)", "    Finished creating butterfly diagram"

    print"(A)", "Finished longitudinally averaging"
    print *

end subroutine longitudeAvg

subroutine getmollweide(loadedFile, probeRadius)
    
    use toolbox_tecplot
    implicit none

    type(savedata), dimension(:), intent(in) :: loadedFile
    real(DP), intent(in) :: probeRadius

    type newValtype

        real(SP), allocatable, dimension(:) :: longitude, latitude, mtheta
        real(SP), allocatable, dimension(:) :: mx, my
        real(SP), allocatable, dimension(:) :: r, theta, phi
        real(SP), allocatable, dimension(:) :: Br, Bt, Bp
        real(SP), allocatable, dimension(:) :: Vr, Vt, Vp
        real(SP), allocatable, dimension(:) :: Etor, Epol

        real(SP), allocatable, dimension(:, :) :: ffdata

    end type newValtype

    real(DP), allocatable, dimension(:) :: radii, radiisrt, tempradii
    logical, dimension(:), allocatable :: mk
    real(DP) :: tol
    real(SP) :: thetaChange

    integer :: numfiles, i, j, node, file, nnoder
    integer, allocatable, dimension(:) :: filetimeOrdered

    character(64) :: writefilename
    type(tecplotFile), allocatable, dimension(:) :: mollweide
    type(newValtype), allocatable, dimension(:) :: newVals

    print"(A)", "Started extracting Mollweide plots"

    numfiles = size(loadedFile)

    allocate (filetimeOrdered(numfiles))
    filetimeOrdered = 0

    allocate (newVals(numfiles))

    do file = 1, numfiles

        do i = 1, file
            if (filetimeOrdered(i) .eq. 0) then
                filetimeOrdered(i) = file
                cycle
            end if
            if (loadedFile(file)%time .lt. loadedFile(filetimeOrdered(i))%time) then
                do j = numfiles, i, -1
                    filetimeOrdered(j) = filetimeOrdered(j - 1)
                end do
                filetimeOrdered(i) = file
                exit
            end if
        end do

        if (file .eq. 1) then

            newVals(file)%r = sqrt(loadedFile(file)%data(1, :)**2 + &
                                loadedFile(file)%data(2, :)**2 + &
                                loadedFile(file)%data(3, :)**2)

            newVals(file)%theta = acos(loadedFile(file)%data(3, :)/newVals(file)%r(:))

            newVals(file)%phi = sign(1e0, loadedFile(file)%data(2, :))*acos(loadedFile(file)%data(1, :)/ &
                                                                sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2))

            newVals(file)%longitude = atan2(loadedFile(file)%data(2, :), loadedFile(file)%data(1, :))
            newVals(file)%latitude = atan2(loadedFile(file)%data(3, :), &
                sqrt(loadedFile(file)%data(1, :)**2 + loadedFile(file)%data(2, :)**2))
            
            newVals(file)%mtheta = newVals(file)%latitude
            do node = 1, loadedFile(file)%numnode

                do
                    thetaChange = (2.*newVals(file)%mtheta(node) + &
                                  sin(2.*newVals(file)%mtheta(node)) - &
                                  PI_SP*sin(newVals(file)%latitude(node))) / &
                                  (4.*(cos(newVals(file)%mtheta(node)))**2)
                    newVals(file)%mtheta(node) = newVals(file)%mtheta(node) - thetaChange
                    if (thetaChange .lt. 1e-4) exit
                end do

            end do

            newVals(file)%mx = newVals(file)%r * 2. * SQRT2_SP / PI_SP * newVals(file)%longitude * cos(newVals(file)%mtheta)
            newVals(file)%my = newVals(file)%r * SQRT2_SP * sin(newVals(file)%mtheta)

        end if

        newVals(file)%Vr = (loadedFile(1)%data(1, :)*loadedFile(file)%data(4, :) + &
                            loadedFile(1)%data(2, :)*loadedFile(file)%data(5, :) + &
                            loadedFile(1)%data(3, :)*loadedFile(file)%data(6, :))/newVals(1)%r(:)

        newVals(file)%Vt = ((loadedFile(1)%data(1, :)*loadedFile(file)%data(4, :) + &
                             loadedFile(1)%data(2, :)*loadedFile(file)%data(5, :))* &
                            loadedFile(1)%data(3, :) - &
                            (loadedFile(1)%data(1, :)**2 + loadedFile(1)%data(2, :)**2)* &
                            loadedFile(file)%data(6, :))/ &
                           (newVals(1)%r*sqrt(loadedFile(1)%data(1, :)**2 + loadedFile(1)%data(2, :)**2))

        newVals(file)%Vp = (-loadedFile(1)%data(2, :)*loadedFile(file)%data(4, :) + &
                            loadedFile(1)%data(1, :)*loadedFile(file)%data(5, :))/ &
                           sqrt(loadedFile(1)%data(1, :)**2 + loadedFile(1)%data(2, :)**2)

        newVals(file)%Br = (loadedFile(1)%data(1, :)*loadedFile(file)%data(7, :) + &
                            loadedFile(1)%data(2, :)*loadedFile(file)%data(8, :) + &
                            loadedFile(1)%data(3, :)*loadedFile(file)%data(9, :))/newVals(1)%r(:)

        newVals(file)%Bt = ((loadedFile(1)%data(1, :)*loadedFile(file)%data(7, :) + &
                             loadedFile(1)%data(2, :)*loadedFile(file)%data(8, :))* &
                            loadedFile(1)%data(3, :) - &
                            (loadedFile(1)%data(1, :)**2 + loadedFile(1)%data(2, :)**2)* &
                            loadedFile(file)%data(9, :))/ &
                           (newVals(1)%r*sqrt(loadedFile(1)%data(1, :)**2 + loadedFile(1)%data(2, :)**2))

        newVals(file)%Bp = (-loadedFile(1)%data(2, :)*loadedFile(file)%data(7, :) + &
                            loadedFile(1)%data(1, :)*loadedFile(file)%data(8, :))/ &
                           sqrt(loadedFile(1)%data(1, :)**2 + loadedFile(1)%data(2, :)**2)

        newVals(file)%Etor = newVals(file)%Bp**2/(8d0*PI_DP)
        newVals(file)%Epol = (newVals(file)%Br**2 + newVals(file)%Bt**2)/(8d0*PI_DP)

    end do

    tol = 1d6
    ! now we have all file data and their calculated new variables loaded,
    ! we need to find each radius at which there is a node

    allocate (tempradii(loadedFile(1)%numnode))
    tempradii = 0d0

    nnoder = 0
    do node = 1, loadedFile(1)%numnode
        do i = 1, nnoder + 1
            if (abs(tempradii(i) - newVals(1)%r(node)) .lt. tol) exit
            if (tempradii(i) .eq. 0d0) then
                tempradii(i) = newVals(1)%r(node)
                nnoder = nnoder + 1
                exit
            end if
        end do
    end do

    allocate (radii(nnoder))
    radii(1:nnoder) = tempradii(1:nnoder)

    ! sort radii into radiisrt
    allocate (radiisrt(nnoder))
    allocate (mk(nnoder))
    mk = .true.

    DO i = 1, nnoder
        radiisrt(i) = MINVAL(radii, mk)
        mk(MINLOC(radii, mk)) = .FALSE.
    END DO


    ! find and remove elements which contain nodes on the opposite side of the central meridian


    ! create and write mollweide files
    allocate(mollweide(numfiles))
    
    do file = 1, numfiles
        allocate(mollweide(file)%zone(1))

        mollweide(file)%fh = 59
        write (writefilename, "(3A)") './postProcess/mollweide/', &
            loadedFile(file)%filename(index(loadedFile(file)%filename, 'TEC/')+4:index(loadedFile(file)%filename, '.plt')-1), &
            "-mollweide.plt"
        mollweide(file)%filename = trim(writefilename)
        mollweide(file)%title = '20x40N3'
        ! x y vr vt vp br bt bp divB
        mollweide(file)%nvar = 9
        
        allocate(mollweide(file)%variables(9))
        ! allocate(mollweide(file)%zone(1)%data(9,))

    end do

end subroutine getmollweide

subroutine testLonAvgMesh

    use toolbox_tecplot
    implicit none

    type(tecplotFile) :: longitudeAveraged

    integer :: i, j, nnoder, nnodet, count
    real(DP) :: rbnd(2), tbnd(2)

    type(avgMesh) :: lonAvg

    nnoder = 4
    nnodet = 6

    rbnd = [1d0, 2d0]
    tbnd = [0d0, PI_DP]

    lonAvg = createLonAvgMesh(nnoder, nnodet, rbnd, tbnd)

    longitudeAveraged%fh = 12
    longitudeAveraged%filename = 'longitudeAveraged.plt'
    longitudeAveraged%title = 'SDSD longitude Averaged'
    longitudeAveraged%filetype = 0
    longitudeAveraged%nvar = 4      ! for testing we only have 4 variables, X Y R Theta
    allocate (longitudeAveraged%variables(longitudeAveraged%nvar))

    longitudeAveraged%variables = [character(len=len(longitudeAveraged%variables(1))) :: "X", "Y", "R", "Theta"]

    allocate (longitudeAveraged%zone(1))
    allocate (longitudeAveraged%zone(1)%minmax(longitudeAveraged%nvar, 2))
    longitudeAveraged%zone(1)%title = 'Zone 1'
    longitudeAveraged%zone(1)%color = -1
    longitudeAveraged%zone(1)%conShare = -1
    longitudeAveraged%zone(1)%hasPassiveVar = 0
    longitudeAveraged%zone(1)%hasVarShare = 0
    longitudeAveraged%zone(1)%prec = 1
    longitudeAveraged%zone(1)%strandid = -1
    longitudeAveraged%zone(1)%time = 0d0        ! for testing we will have time = 0 - change to time of source file later

    longitudeAveraged%zone(1)%type = 0
    longitudeAveraged%zone(1)%Imax = nnoder
    longitudeAveraged%zone(1)%Jmax = nnodet
    longitudeAveraged%zone(1)%Kmax = 1

    allocate (longitudeAveraged%zone(1)%data(longitudeAveraged%nvar, nnoder*nnodet))
    longitudeAveraged%zone(1)%data(:, :) = 0.0

    do j = 1, nnodet
        do i = 1, nnoder
            count = (j - 1)*nnoder + i
            longitudeAveraged%zone(1)%data(1, count) = real(lonAvg%x(i, j), kind=SP)
            longitudeAveraged%zone(1)%data(2, count) = real(lonAvg%y(i, j), kind=SP)
            longitudeAveraged%zone(1)%data(3, count) = real(lonAvg%r(i), kind=SP)
            longitudeAveraged%zone(1)%data(4, count) = real(lonAvg%theta(j), kind=SP)
        end do
    end do

    do i = 1, longitudeAveraged%nvar
        longitudeAveraged%zone(1)%minmax(i, 1) = minval(longitudeAveraged%zone(1)%data(i, :))
        longitudeAveraged%zone(1)%minmax(i, 2) = maxval(longitudeAveraged%zone(1)%data(i, :))
    end do

    call writeTecplotFile_plt(longitudeAveraged)

end subroutine testLonAvgMesh

