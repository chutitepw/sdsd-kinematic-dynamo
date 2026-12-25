MODULE toolbox_tecplot

    ! * prevent implied variable types *
    implicit none

    ! ** specify module utilities **
    ! NOTES:
    ! most of this is unused, but left in just in case (mainly for deveopment purposes)
    ! alternatively you could include the mt_type module directly (this was avoided to make this module entirely independent)
    ! if you do choose to the MaxTools (mt) suite in your projects then I would use mt_type
    ! * symbolic names for kind types of 4, 2, and 1 byte integers *
    integer, parameter :: I4B = SELECTED_INT_KIND(9)
    integer, parameter :: I2B = SELECTED_INT_KIND(4)
    integer, parameter :: I1B = SELECTED_INT_KIND(2)
    ! * symbolic names for kind types of single and double precision reals *
    integer, parameter :: SP = KIND(1.0)
    integer, parameter :: DP = KIND(1.0D0)
    ! * symbolic names for kind types of single and double precision complex *
    integer, parameter :: SPC = KIND((1.0, 1.0))
    integer, parameter :: DPC = KIND((1.0D0, 1.0D0))
    ! * symbolic name for kind type of default logical *
    integer, parameter :: LGT = KIND(.true.)
    ! * frequently used mathematical constants (with precision to spare) *
    real(SP), parameter :: PI_SP = 3.141592653589793238462643383279502884197_sp
    real(DP), parameter :: PI_DP = 4d0*atan(1d0)
    real(SP), parameter :: PIO2_SP = 1.57079632679489661923132169163975144209858_sp
    real(DP), parameter :: PIO2_DP = 1.57079632679489661923132169163975144209858_dp
    real(SP), parameter :: TWOPI_SP = 6.283185307179586476925286766559005768394_sp
    real(DP), parameter :: TWOPI_DP = 6.283185307179586476925286766559005768394_dp
    real(SP), parameter :: SQRT2_SP = 1.41421356237309504880168872420969807856967_sp
    real(DP), parameter :: SQRT2_DP = 1.41421356237309504880168872420969807856967_dp

    ! * Tecplot File derived data type *
    type, private :: tecplotzone

        ! integer :: k

        character(256) :: title
        integer :: strandid, color, type
        ! type:
        !   0 = ordered
        !   1 = FE line segment
        !   2 = FE triangle
        !   3 = FE quadrilateral
        !   4 = FE tetrahedron
        !   5 = FE brick
        integer :: Imax, Jmax, Kmax, numnode, numelem
        integer :: hasPassiveVar, hasVarShare, conShare, prec
        integer, allocatable, dimension(:) :: passiveVar, varShare

        real(DP) :: time
        real(DP), allocatable, dimension(:, :) :: minmax
        real(SP), allocatable, dimension(:, :) :: data
        integer, allocatable, dimension(:, :) :: conn

    end type tecplotzone

    type :: tecplotFile

        character(64) :: filename
        integer :: fh

        character(64) :: title
        character(64), allocatable :: variables(:)
        integer :: filetype, nvar

        type(tecplotzone), allocatable :: zone(:)

    end type tecplotFile

    type avgMesh

        real(DP), allocatable, dimension(:) :: r, theta
        real(DP), allocatable, dimension(:,:) :: x, y

        real(DP) :: dr, dtheta

        integer, allocatable, dimension(:,:) :: repeat

    end type avgMesh

    type saveRepeatedNodes

        integer :: numrepnod
        integer, allocatable :: repnod(:)

    end type saveRepeatedNodes

    type savedata

        character(64) :: filename

        character(64), allocatable :: variables(:)
        integer :: nvar

        real(DP) :: time
        real(SP), allocatable, dimension(:,:) :: data
        integer, allocatable, dimension(:,:) :: conn

        integer :: Imax, Jmax, Kmax, numnode, numelem

    end type savedata

CONTAINS

    subroutine read_cmd_args(tecFolder,report_minmax,radAvg_rnodes,lonAvg_rnodes,lonAvg_tnodes,lonAvg_tbnd,lonAvg_bbnd)

        implicit none

        real(DP), parameter :: solar_radius = 695.7d8

        character(len=32), intent(out) :: tecFolder
        integer, intent(out) :: radAvg_rnodes, report_minmax
        integer, intent(out) :: lonAvg_rnodes, lonAvg_tnodes
        real(DP) :: readflt, saveflt
        real(DP), intent(out) :: lonAvg_tbnd, lonAvg_bbnd

        integer :: numargs, i, indsave = 1, ind1, ind2, readint, saveint, folderFlag = 0, argtypeflag = 0, whitespace_flag
        character(len=32*8) :: tempfolder, arg1
        character(len=32), dimension(:), allocatable :: args

        report_minmax = 0; radAvg_rnodes = 0; lonAvg_rnodes = 0; lonAvg_tnodes = 0; lonAvg_tbnd = 0d0; lonAvg_bbnd = 0d0;

        call execute_command_line("mkdir -p new_postProcess/lonAvg")

        call get_command_argument(1,arg1)

        numargs = 1
        whitespace_flag = 0
        do i = 1, len_trim(arg1)
            if (arg1(i:i) == ' ' .and. whitespace_flag == 0) then
                numargs = numargs + 1
                argtypeflag = 1
                whitespace_flag = 1
            else if (arg1(i:i) /= ' ') then
                whitespace_flag = 0
            end if
        end do

        if (argtypeflag == 0) numargs = command_argument_count()

        ! print *
        ! print '(2a)', 'first input argument: ', arg1
        ! print '(i0,a)', numargs, ' input arguments'
        ! print *

        allocate (args(numargs))
        do i = 1, numargs
            if (argtypeflag == 0) then
                call get_command_argument(i,args(i))
            else if (argtypeflag == 1) then
                whitespace_flag = 0
                do ind1 = indsave, len_trim(arg1)
                    if (arg1(ind1:ind1) == ' ' .or. ind1 == len_trim(arg1)) then
                        args(i) = arg1(indsave:ind1)
                        whitespace_flag = 1
                    end if
                    if (whitespace_flag == 1 .and. arg1(ind1:ind1) /= ' ') then
                        indsave = ind1
                        exit
                    end if
                end do
            end if

            ! print '(a,i0,2a)', 'argument ', i, ' : ', args(i)

            if (args(i) == '-h' .or. args(i) == '--help') then
                print *
                print '(a)', "Post-processing code for TecPlot files written by CHORUS and SDSD."
                print '(a)', "Written by Russell Hankey. Last updated on 09/27/2025."
                print *
                print '(a)', "This code is meant to do longitudinal and radial averaging on the spherical mesh data outputted"
                print '(a)', "by the CHORUS and SDSD codes. The files loaded into this code are only allowed to have 1 zone."
                print '(a)', "Post-processed files are placed in the directory ./new_postProcess and ./new_postProcess/lonAvg. This"
                print '(a)', "directory will be created if it does not already exist. This code creates TecPlot files in the"
                print '(a)', "TecPlot 2008 version (!TDV111)."
                print *
                print '(a)', "Argument options:"
                print '(a)', "    -ravg:rlvls=<radial_nodes>           Set the number of radial nodes for radial averaging to <radial_nodes>."
                print '(a)', "                                             Default: -ravg:rlvls=19*3"
                print '(a)', "    -lonavg:rlvls=<radial_nodes>         Set the number of radial nodes for longitudinal averaging to <radial_nodes>."
                print '(a)', "                                             Default: -lonavg:rlvls=19*3"
                print '(a)', "    -lonavg:tlvls=<latitudinal_nodes>    Set the number of latitudinal nodes for longitudinal averaging to <latitudinal_nodes>."
                print '(a)', "                                             Default: -lonavg:rlvls=39*3"
                print '(a)', "    -lonavg:tbnd_ndim=<nondim_radius>    Set the top boundary for longitudinal averaging to <nondim_radius> * 6.957d10 cm."
                print '(a)', "                                             Default: -lonavg:tbnd_ndim=1d0"
                print '(a)', "    -lonavg:bbnd_ndim=<nondim_radius>    Set the bottom boundary for longitudinal averaging to <nondim_radius> * 6.957d10 cm."
                print '(a)', "                                             Default: -lonavg:bbnd_ndim=0.69d0"
                print '(a)', "    -lonavg:tbnd=<radius>                Set the top boundary for longitudinal averaging to <radius> cm."
                print '(a)', "                                             Default: -lonavg:tbnd=6.957d10"
                print '(a)', "    -lonavg:bbnd=<radius>                Set the bottom boundary for longitudinal averaging to <radius> cm."
                print '(a)', "                                             Default: -lonavg:bbnd=0.69d0*6.957d10"
                print '(a)', "    -tecFolder=<folder_path>             Set the folder to find TecPlot files. Make sure only .plt files are in this folder."
                print '(a)', "                                             Default: -tecFolder=./new_TEC"
                print '(a)', "    -minmax=<minmax_option>              Set if and how the minimum and maximum should be reported."
                print '(a)', "                                             Default: -minmax=0"
                print '(a)', "                                             Options:"
                print '(a)', "                                                 - 0:  don't report min and max"
                print '(a)', "                                                 - 1:  report min and max for every variable in every TEC file and continue running"
                print '(a)', "                                                 - 10: report min and max for every variable in every TEC file and stop running"
                print '(a)', "                                                 - 2:  report min and max for every variable in radavg, timelonavg, and butterfly files"
                print '(a)', "                                                       - also report the min and max over the whole time range for lonavg files"
                print '(a)', "                                                 - 3:  report min and max for every variable in every output file"
                print *
            end if

            if (args(i) == '-u' .or. args(i) == '--updates') then
                print *
                print '(a)', "Current Version: 2025.09.27"
                print *
                print '(a)', "Version 2025.07.21: Updated to accept command line options"
                print '(a)', "                    - Allows properties of the output mesh to be determined at runtime"
                print '(a)', "                    - Allows the folder containing the TEC files to be specified"
                print *
                print '(a)', "Version 2025.07.29: Updated to accept one command line option containing multiple options separated by whitespace"
                print '(a)', "                    - Multiple forms of input arguments are now supported. Examples:"
                print '(a)', "                        - ./postProcess.exe -ravg:rlvls=4   -lonavg:rlvls=65    -lonavg:tlvls=3*5*4"
                print '(a)', "                            - This was the original way, and it seemed to be the intended way to use command line arguments."
                print '(a)', "                              However, for some unknown reason, NAS only accepts one argument."
                print '(a)', "                        - ./postProcess.exe '-ravg:rlvls=4  -lonavg:rlvls=4*5 -lonavg:tlvls=43'"
                print '(a)', "                            - This format passes one argument to the command, and is now an acceptable format for this executable."
                print '(a)', "                        - Note: the varying whitespace between options is intentional to show that the amount of whitespace does not matter."
                print '(a)', "                        - Note: integer multiplication is allowed for inputs."
                print '(a)', "                    - The minmax option has been added, allowing for min and max to be reported during execution."
                print *
                print '(a)', "Version 2025.09.27: Changed the default TEC folder to new_TEC for current helicity calculation"
                print '(a)', "                    - Current helicity calculation is added, requiring the input TEC files to include the Jx, Jy, and Jz variables (current density)."
            end if

            ind1 = index(args(i),'=')
            if (args(i)(1:ind1) == '-ravg:rlvls=') then
                saveint = 1
                do
                    ind2 = index(args(i)(ind1+1:len(args(i))),'*')
                    if (ind2 .eq. 0) then
                        read(args(i)(ind1+1:len(args(i))), *) readint
                    else
                        read(args(i)(ind1+1:ind1+ind2-1), *) readint
                    end if
                    saveint = saveint * readint
                    ind1 = ind1+ind2
                    if (ind2 .eq. 0) exit
                end do
                radAvg_rnodes = saveint
            else if (args(i)(1:ind1) == '-lonavg:rlvls=') then
                saveint = 1
                do
                    ind2 = index(args(i)(ind1+1:len(args(i))),'*')
                    if (ind2 .eq. 0) then
                        read(args(i)(ind1+1:len(args(i))), *) readint
                    else
                        read(args(i)(ind1+1:ind1+ind2-1), *) readint
                    end if
                    saveint = saveint * readint
                    ind1 = ind1+ind2
                    if (ind2 .eq. 0) exit
                end do
                lonAvg_rnodes = saveint
            else if (args(i)(1:ind1) == '-lonavg:tlvls=') then
                saveint = 1
                do
                    ind2 = index(args(i)(ind1+1:len(args(i))),'*')
                    if (ind2 .eq. 0) then
                        read(args(i)(ind1+1:len(args(i))), *) readint
                    else
                        read(args(i)(ind1+1:ind1+ind2-1), *) readint
                    end if
                    saveint = saveint * readint
                    ind1 = ind1+ind2
                    if (ind2 .eq. 0) exit
                end do
                lonAvg_tnodes = saveint
            else if (args(i)(1:ind1) == '-lonavg:tbnd_ndim=') then
                saveflt = 1d0
                do
                    ind2 = index(args(i)(ind1+1:len(args(i))),'*')
                    if (ind2 .eq. 0) then
                        read(args(i)(ind1+1:len(args(i))), *) readflt
                    else
                        read(args(i)(ind1+1:ind1+ind2-1), *) readflt
                    end if
                    saveflt = saveflt * readflt
                    ind1 = ind1+ind2
                    if (ind2 .eq. 0) exit
                end do
                lonAvg_tbnd = saveflt*solar_radius
            else if (args(i)(1:ind1) == '-lonavg:bbnd_ndim=') then
                saveflt = 1d0
                do
                    ind2 = index(args(i)(ind1+1:len(args(i))),'*')
                    if (ind2 .eq. 0) then
                        read(args(i)(ind1+1:len(args(i))), *) readflt
                    else
                        read(args(i)(ind1+1:ind1+ind2-1), *) readflt
                    end if
                    saveflt = saveflt * readflt
                    ind1 = ind1+ind2
                    if (ind2 .eq. 0) exit
                end do
                lonAvg_bbnd = saveflt*solar_radius
            else if (args(i)(1:ind1) == '-lonavg:tbnd=') then
                saveflt = 1d0
                do
                    ind2 = index(args(i)(ind1+1:len(args(i))),'*')
                    if (ind2 .eq. 0) then
                        read(args(i)(ind1+1:len(args(i))), *) readflt
                    else
                        read(args(i)(ind1+1:ind1+ind2-1), *) readflt
                    end if
                    saveflt = saveflt * readflt
                    ind1 = ind1+ind2
                    if (ind2 .eq. 0) exit
                end do
                lonAvg_tbnd = saveflt
            else if (args(i)(1:ind1) == '-lonavg:bbnd=') then
                saveflt = 1d0
                do
                    ind2 = index(args(i)(ind1+1:len(args(i))),'*')
                    if (ind2 .eq. 0) then
                        read(args(i)(ind1+1:len(args(i))), *) readflt
                    else
                        read(args(i)(ind1+1:ind1+ind2-1), *) readflt
                    end if
                    saveflt = saveflt * readflt
                    ind1 = ind1+ind2
                    if (ind2 .eq. 0) exit
                end do
                lonAvg_bbnd = saveflt
            else if (args(i)(1:ind1) == '-tecFolder=') then
                read(args(i)(ind1+1:len(args(i))), '(a)') tempfolder
                if (tempfolder(len_trim(tempfolder):len_trim(tempfolder)) == '/') then
                    tecFolder = tempfolder(1:len_trim(tempfolder)-1)
                else
                    tecFolder = tempfolder(1:len_trim(tempfolder)-1)
                end if
                folderFlag = 1
            else if (args(i)(1:ind1) == '-minmax=') then
                read(args(i)(ind1+1:ind1+1), *) report_minmax
            end if
        end do

        do i = 1, numargs
            if (args(i) == '-h' .or. args(i) == '--help' .or. args(i) == '-u' .or. args(i) == '--updates') stop
        end do

        if (radAvg_rnodes .eq. 0) radAvg_rnodes = 19*3
        if (lonAvg_rnodes .eq. 0) lonAvg_rnodes = 19*3
        if (lonAvg_tnodes .eq. 0) lonAvg_tnodes = 39*3
        if (lonAvg_tbnd .eq. 0d0) lonAvg_tbnd = solar_radius
        if (lonAvg_bbnd .eq. 0d0) lonAvg_bbnd = 0.69d0*solar_radius
        if (folderFlag .eq. 0) write(tecFolder, '(a)') './new_TEC'

    end subroutine read_cmd_args

    subroutine lsDirectory(folder,stationFileNames)
        ! folder should include the parent directory, even if it's just "./"
        implicit none
        ! The returned strings include files and directories. Put all desired files in a single directory for only files

        real :: r
        integer :: i, reason, NstationFiles, iStation
        character(*), intent(in) :: folder
        character(LEN=100) :: command
        character(*), dimension(:), allocatable, intent(out) :: stationFileNames
    
        ! get the files
        write(command,"(3A)") 'ls ',folder,' > fileContents.txt'
        call system(trim(command))
        open (31, FILE='fileContents.txt', action="read")
        !how many
        i = 0
        do
            read (31, FMT='(a)', iostat=reason) r
            if (reason /= 0) EXIT
            i = i + 1
        end do
        NstationFiles = i
        ! write (*, '(a,I0)') "Number of station files: ", NstationFiles
        allocate (stationFileNames(NstationFiles))
        rewind (31)
        do i = 1, NstationFiles
            read (31, '(a)') stationFileNames(i)
            if (folder(len(trim(folder)):len(trim(folder))) .ne. '/') then
                stationFileNames(i) = trim(folder)//'/'//trim(stationFileNames(i))
            else
                stationFileNames(i) = trim(folder)//trim(stationFileNames(i))
            end if
        end do
        close(31)
        call system('rm fileContents.txt')

    end subroutine lsDirectory

    subroutine readTecplotFile_plt(filename, tecfile)

        implicit none

        integer :: ios

        character(*), intent(in) :: filename
        character(8) :: magicnum

        type(tecplotFile), intent(out) :: tecfile
        type(tecplotFile) :: tempTecZone
        real(SP) :: spinput

        integer :: i, j, ivar, intinput, numzones
        integer :: specvarloc, loc11fn, miscfn

        tecfile%filename = trim(filename)
        tecfile%fh = 14

        specvarloc = 0  ! we can assume the location of our variables is on the nodes
        loc11fn = 0     ! not really sure how to use this, so will keep as 0
        miscfn = 0      ! also not sure how to use this

        numzones = 0
        allocate (tecfile%zone(numzones))

        open (tecfile%fh, iostat=ios, file=trim(tecfile%filename), access='stream', status='old', form='unformatted')
        if (ios .ne. 0) then
            print *, ios
            print *, tecfile%fh
            print *, trim(tecfile%filename)

            stop 'error opening file'
        end if

        read (tecfile%fh) magicnum
        if (magicnum .ne. '#!TDV111') stop "magic num error"    ! we know what the magicnum should be for this test

        read (tecfile%fh) intinput
        if (intinput .ne. 1) stop "base integer error"  ! we know that the next input should be the integer 1

        read (tecfile%fh) tecfile%filetype

        i = 0
        tecfile%title = ''
        do
            i = i + 1
            read (tecfile%fh) intinput
            if (intinput .eq. 0) exit
            tecfile%title(i:i) = char(intinput)
        end do

        read (tecfile%fh) tecfile%nvar
        allocate (tecfile%variables(tecfile%nvar))

        do ivar = 1, tecfile%nvar
            i = 0
            tecfile%variables(ivar) = ''
            do
                i = i + 1
                read (tecfile%fh) intinput
                if (intinput .eq. 0) exit
                tecfile%variables(ivar) (i:i) = char(intinput)
            end do
        end do

        read (tecfile%fh) spinput

        ! For testing we are assuming that the zone marker comes right after the variables.
        ! This does not generally need to be the case, but most of our files follow this form.
        if (spinput .ne. 299.) stop "zone in header error"

        ! to read multiple zones, make this into a loop
        numzones = numzones + 1
        allocate (tempTecZone%zone(size(tecfile%zone(:))))
        tempTecZone%zone = tecfile%zone
        deallocate (tecfile%zone)
        allocate (tecfile%zone(numzones))
        tecfile%zone(1:numzones - 1) = tempTecZone%zone(:)
        deallocate (tempTecZone%zone)

        allocate (tecfile%zone(numzones)%minmax(tecfile%nvar, 2))
        allocate (tecfile%zone(numzones)%passiveVar(tecfile%nvar))
        allocate (tecfile%zone(numzones)%varShare(tecfile%nvar))

        i = 0
        tecfile%zone(numzones)%title = ''
        do
            i = i + 1
            read (tecfile%fh) intinput
            if (intinput .eq. 0) exit
            tecfile%zone(numzones)%title(i:i) = char(intinput)
        end do

        read (tecfile%fh) tecfile%zone(numzones)%strandid
        read (tecfile%fh) intinput          ! seems to just be a separater
        if (intinput .ne. 0) stop "152"     ! this should be 0

        read (tecfile%fh) tecfile%zone(numzones)%time
        read (tecfile%fh) tecfile%zone(numzones)%color
        read (tecfile%fh) tecfile%zone(numzones)%type
        read (tecfile%fh) specvarloc, loc11fn, miscfn
        read (tecfile%fh) intinput          ! also seems to be a separater
        if (intinput .ne. 0) stop "159"     ! this should be 0

        if (tecfile%zone(numzones)%type .ne. 0) then
            read (tecfile%fh) tecfile%zone(numzones)%numnode
            read (tecfile%fh) tecfile%zone(numzones)%numelem

            allocate (tecfile%zone(numzones)%data(tecfile%nvar, tecfile%zone(numzones)%numnode))
            if (tecfile%zone(numzones)%type .eq. 1) then
                allocate (tecfile%zone(numzones)%conn(tecfile%zone(numzones)%numelem, 2))
            else if (tecfile%zone(numzones)%type .eq. 2) then
                allocate (tecfile%zone(numzones)%conn(tecfile%zone(numzones)%numelem, 3))
            else if (tecfile%zone(numzones)%type .eq. 3) then
                allocate (tecfile%zone(numzones)%conn(tecfile%zone(numzones)%numelem, 4))
            else if (tecfile%zone(numzones)%type .eq. 5) then
                allocate (tecfile%zone(numzones)%conn(tecfile%zone(numzones)%numelem, 8))
            end if

            read (tecfile%fh) intinput          ! Icelldim
            if (intinput .ne. 0) stop "164"     ! this should be 0
            read (tecfile%fh) intinput          ! Jcelldim
            if (intinput .ne. 0) stop "166"     ! this should be 0
            read (tecfile%fh) intinput          ! Kcelldim
            if (intinput .ne. 0) stop "168"     ! this should be 0
        else
            read (tecfile%fh) tecfile%zone(numzones)%Imax
            read (tecfile%fh) tecfile%zone(numzones)%Jmax
            read (tecfile%fh) tecfile%zone(numzones)%Kmax

            allocate (tecfile%zone(numzones)%data(tecfile%nvar, &
            tecfile%zone(numzones)%Imax*tecfile%zone(numzones)%Jmax*tecfile%zone(numzones)%Kmax))
        end if

        read (tecfile%fh) intinput          ! auxiliary data (not gonna do this, so is 0)
        if (intinput .ne. 0) stop "170"     ! this should be 0

        read (tecfile%fh) spinput

        ! because we know there is only 1 zone in this test file, we do not loop and we know that spinput should be 357.0
        if (spinput .ne. 357.) stop "end of header error"
        numzones = 0

        read (tecfile%fh) spinput

        ! we also know that for this testfile, the next spinput to come up should be 299.0 for a data zone
        if (spinput .ne. 299.) stop "start of zone data error"

        ! to read multiple zones, make this into a loop
        numzones = numzones + 1

        do ivar = 1, tecfile%nvar
            read (tecfile%fh) tecfile%zone(numzones)%prec   ! overwrites itself because prec is not an array, but for this test problem we know prec is always the same
        end do

        read (tecfile%fh) tecfile%zone(numzones)%hasPassiveVar

        if (tecfile%zone(numzones)%hasPassiveVar .ne. 0) then
            do i = 1, tecfile%nvar
                read (tecfile%fh) tecfile%zone(numzones)%passiveVar(i)
            end do
        end if

        read (tecfile%fh) tecfile%zone(numzones)%hasVarShare

        if (tecfile%zone(numzones)%hasVarShare .ne. 0) then
            do i = 1, tecfile%nvar
                read (tecfile%fh) tecfile%zone(numzones)%varShare(i)
            end do
        end if

        read (tecfile%fh) tecfile%zone(numzones)%conShare

        do ivar = 1, tecfile%nvar
            read (tecfile%fh) tecfile%zone(numzones)%minmax(ivar, 1), tecfile%zone(numzones)%minmax(ivar, 2)
        end do

        ! data in specified precision of 1st variable at each node,
        ! then 2nd variable at each node, etc.

        do ivar = 1, tecfile%nvar
            do i = 1, tecfile%zone(numzones)%numnode
                read (tecfile%fh) tecfile%zone(numzones)%data(ivar, i)
            end do
        end do

        ! write(tecfile%fh) 0
        ! if filetype not solution:
        !   if not sharing connectivity:
        !       a number of int32 (presumably the 8 nodes for each element)
        !           element1node1 element1node2 ... element2node1 element2node2 ...

        if (tecfile%zone(numzones)%type .ne. 0) then
            if (tecfile%filetype .ne. 2) then
                if (tecfile%zone(numzones)%conShare .eq. -1) then
                    do i = 1, tecfile%zone(numzones)%numelem
                        do j = 1, size(tecfile%zone(numzones)%conn(1, :))
                            read (tecfile%fh) tecfile%zone(numzones)%conn(i, j)
                        end do
                    end do
                end if
            end if
        end if

        close (tecfile%fh)

    end subroutine readTecplotFile_plt

    subroutine writeTecplotFile_plt(tecfile)

        implicit none
    
        integer :: ios
    
        type(tecplotFile), intent(in) :: tecfile
    
        integer :: i, j, ivar
        integer :: specvarloc, loc11fn, miscfn
    
        specvarloc = 0  ! we can assume the location of our variables is on the nodes
        loc11fn = 0     ! not really sure how to use this, so will keep as 0
        miscfn = 0      ! also not sure how to use this
    
        open (tecfile%fh, iostat=ios, file=trim(tecfile%filename), access='stream', status='replace', form='unformatted')
        if (ios .ne. 0) print *, 'error opening file'
    
        write (tecfile%fh) '#!TDV111', 1, tecfile%filetype
    
        do i = 1, len(trim(tecfile%title))
            write (tecfile%fh) ichar(tecfile%title(i:i))
        end do
    
        write (tecfile%fh) 0, tecfile%nvar
    
        do ivar = 1, tecfile%nvar
            do i = 1, len(trim(tecfile%variables(ivar)))
                write (tecfile%fh) ichar(tecfile%variables(ivar) (i:i))
            end do
            write (tecfile%fh) 0
        end do
    
        write (tecfile%fh) 299.0     ! zone marker
    
        do i = 1, len(trim(tecfile%zone(1)%title))
            write (tecfile%fh) ichar(tecfile%zone(1)%title(i:i))
        end do
        write (tecfile%fh) 0
    
        write (tecfile%fh) tecfile%zone(1)%strandid, 0
        write (tecfile%fh) tecfile%zone(1)%time
        write (tecfile%fh) tecfile%zone(1)%color, tecfile%zone(1)%type, specvarloc, loc11fn, miscfn, 0
    
        if (tecfile%zone(1)%type .ne. 0) then
            write (tecfile%fh) tecfile%zone(1)%numnode, tecfile%zone(1)%numelem
            write (tecfile%fh) 0, 0, 0
        else
            write (tecfile%fh) tecfile%zone(1)%Imax, tecfile%zone(1)%Jmax, tecfile%zone(1)%Kmax
        end if

        write (tecfile%fh) 0
    
        write (tecfile%fh) 357.0     ! end of header
    
        write (tecfile%fh) 299.0     ! zone marker
    
        do ivar = 1, tecfile%nvar
            write (tecfile%fh) tecfile%zone(1)%prec
        end do
    
        write (tecfile%fh) tecfile%zone(1)%hasPassiveVar
    
        if (tecfile%zone(1)%hasPassiveVar .ne. 0) then
            do i = 1, tecfile%nvar
                write (tecfile%fh) tecfile%zone(1)%passiveVar(i)
            end do
        end if
    
        write (tecfile%fh) tecfile%zone(1)%hasVarShare
    
        if (tecfile%zone(1)%hasVarShare .ne. 0) then
            do i = 1, tecfile%nvar
                write (tecfile%fh) tecfile%zone(1)%varShare(i)
            end do
        end if
    
        write (tecfile%fh) tecfile%zone(1)%conShare
    
        do ivar = 1, tecfile%nvar
            write (tecfile%fh) tecfile%zone(1)%minmax(ivar, 1), tecfile%zone(1)%minmax(ivar, 2)
        end do
    
        ! data in specified precision of 1st variable at each node,
        ! then 2nd variable at each node, etc.
    
        do ivar = 1, tecfile%nvar
            do i = 1, size(tecfile%zone(1)%data(1,:))
                write (tecfile%fh) tecfile%zone(1)%data(ivar, i)
            end do
        end do
    
        ! write(tecfile%fh) 0
        ! if filetype not solution:
        !   if not sharing connectivity:
        !       a number of int32 (presumably the 8 nodes for each element)
        !           element1node1 element1node2 ... element2node1 element2node2 ...
    
        if (tecfile%zone(1)%type .ne. 0) then
            if (tecfile%filetype .ne. 2) then
                if (tecfile%zone(1)%conShare .eq. -1) then
                    do i = 1, tecfile%zone(1)%numelem
                        do j = 1, size(tecfile%zone(1)%conn(1, :))
                            write (tecfile%fh) tecfile%zone(1)%conn(i, j)
                        end do
                    end do
                end if
            end if
        end if
    
        close (tecfile%fh)
    
    end subroutine writeTecplotFile_plt

    subroutine getTecplotFiles(dir,numfilesin,loadedFile,report_minmax)

        implicit none

        character(*), intent(in) :: dir
        integer, intent(in) :: numfilesin, report_minmax

        type (savedata), allocatable, dimension(:), intent(inout) :: loadedFile
        type (tecplotFile) :: loadedTecFile

        integer :: file, numfiles, compfile, element, node, ivar
        character(64), allocatable, dimension(:) :: filenames


        print"(A)", "Started loading files"

        ! make sure only .plt files are in the directory; code breaks if other files or directories are present
        call lsDirectory(trim(dir), filenames)
        if (numfilesin .lt. 1) then
            numfiles = size(filenames)
        else
            numfiles = numfilesin
        end if
        
        allocate(loadedFile(numfiles))

        compfile = 1    ! file to compare connectivity with

        do file = 1, numfiles

            ! load the tecplot file in binary
            call readTecplotFile_plt(filenames(file), loadedTecFile)

            ! set header information
            loadedFile(file)%filename = trim(loadedTecFile%filename)
            loadedFile(file)%nvar = loadedTecFile%nvar
            loadedFile(file)%time = loadedTecFile%zone(1)%time
            loadedFile(file)%numnode = loadedTecFile%zone(1)%numnode
            loadedFile(file)%numelem = loadedTecFile%zone(1)%numelem

            ! allocate and load variables
            allocate(loadedFile(file)%variables(loadedFile(file)%nvar))
            loadedFile(file)%variables = loadedTecFile%variables

            ! allocate and load data
            allocate(loadedFile(file)%data(loadedFile(file)%nvar,loadedFile(file)%numnode))
            loadedFile(file)%data = loadedTecFile%zone(1)%data

            if (file .eq. 1) then

                ! allocate and load connectivity
                allocate(loadedFile(file)%conn(loadedFile(file)%numelem,8))
                loadedFile(file)%conn = loadedTecFile%zone(1)%conn

            else

                ! check the connectivity, if it is different then allocate and save it
parentDo:       do element = 1, loadedFile(compfile)%numelem
                    do node = 1, 8
                        if (loadedTecFile%zone(1)%conn(element,node) .ne. loadedFile(compfile)%conn(element,node)) then
                            
                            compfile = file

                            ! allocate and load connectivity
                            allocate(loadedFile(file)%conn(loadedFile(file)%numelem,8))
                            loadedFile(file)%conn = loadedTecFile%zone(1)%conn

                            exit parentDo

                        end if
                    end do
                end do parentDo

            end if

            print "(2A)", "    Loaded ", trim(filenames(file))

            if (report_minmax == 1 .or. report_minmax == 10) then
                do ivar = 1, loadedTecFile%nvar
                    print "(2a)", "        ", loadedTecFile%variables(ivar)
                    print "(2(a,G0.8))", "            Min: ", loadedTecFile%zone(1)%minmax(ivar,1), " Max: ", loadedTecFile%zone(1)%minmax(ivar,2)
                end do
            end if

        end do

        print "(A)", "Finished loading files"
        print *

        if (report_minmax == 10) then
            print "(a)", "minmax option set to stop here"
            stop
        end if

    end SUBROUTINE getTecplotFiles

    function createLonAvgMesh(nnoder,nnodet,rbnd,thetabnd) result(lonAvg)

        implicit none

        integer, intent(in) :: nnoder, nnodet
        real(DP), intent(in) :: rbnd(2), thetabnd(2)

        character(64) :: fmt
        integer :: i, j, nelemr, nelemt, count
        real(DP) :: dr, dtheta
        
        type(avgMesh) :: lonAvg

        allocate(lonAvg%r(nnoder),lonAvg%theta(nnodet))
        allocate(lonAvg%x(nnoder,nnodet),lonAvg%y(nnoder,nnodet))
        allocate(lonAvg%repeat(nnoder,nnodet))
        lonAvg%repeat = 0

        nelemr = nnoder - 1
        nelemt = nnodet - 1

        dr = (rbnd(2) - rbnd(1))/real(nelemr,kind=DP)
        dtheta = (thetabnd(2) - thetabnd(1))/real(nelemt,kind=DP)
        
        lonAvg%dr = dr
        lonavg%dtheta = dtheta
        
        do i = 1, nnoder
            lonAvg%r(i) = rbnd(1) + real(i-1,kind=DP)*dr
        end do
        
        do i = 1, nnodet
            lonAvg%theta(i) = thetabnd(1) + real(i-1,kind=DP)*dtheta
        end do
        
        ! write(fmt,"(A,I0,A)") "(A,",nnoder,"(2X,G12.6))"
        ! printfmt, "r:    ",r
        ! write(fmt,"(A,I0,A)") "(A,",nnodet,"(2X,G12.6))"
        ! printfmt, "theta:",theta
        ! print*
        
        do i = 1, nnoder
            do j = 1, nnodet
                lonAvg%x(i,j) = lonAvg%r(i)*sin(lonAvg%theta(j))
                lonAvg%y(i,j) = lonAvg%r(i)*cos(lonAvg%theta(j))
            end do
        end do
        
        ! write(fmt,"(A,I0,A)") "(",nnoder,"(2X,G12.6))"
        ! print"(A)", "x:"
        ! printfmt, x
        ! print"(A)", "y:"
        ! printfmt, y

    end function createLonAvgMesh

    function getRepeatedNodes(sourceFile) result(repeatedNodes)

        implicit none

        type (savedata), intent(in) :: sourceFile

        type (saveRepeatedNodes) :: repeatedNodes
        
        integer, allocatable :: trepnod(:)
        real(SP) :: prevreport, tol

        integer :: node, i

        print'(A)', "Finding repeated nodes"

        ! call readTecplotFile_plt(filename, sourceFile)
        ! print"(2A)", "    Loaded ", trim(filename)
        ! print*

        tol = 1e0
        allocate(trepnod(sourceFile%numnode))
        repeatedNodes%numrepnod = 0
        prevreport = 0
        do node = 1, sourceFile%numnode
            if (abs(real(node)/real(sourceFile%numnode) * 100. - prevReport) .ge. 1e0) then
                prevReport = real(node)/real(sourceFile%numnode) * 100.
                print'(A,i0,A,i0,A,i0)','    ',int(prevReport),'.',int((prevReport-int(prevReport))*1e1),&
                                     '% through nodes; Number of repeated nodes: ',repeatedNodes%numrepnod
            endif
            do i = 1, node - 1
                if(abs(sourceFile%data(1,node)-&
                        sourceFile%data(1,i)) .lt. tol .and. &
                    abs(sourceFile%data(2,node)-&
                        sourceFile%data(2,i)) .lt. tol .and. &
                    abs(sourceFile%data(3,node)-&
                        sourceFile%data(3,i)) .lt. tol) then
                    repeatedNodes%numrepnod = repeatedNodes%numrepnod + 1
                    trepnod(repeatedNodes%numrepnod) = node
                    exit
                end if
            end do 
        end do

        allocate(repeatedNodes%repnod(repeatedNodes%numrepnod))
        repeatedNodes%repnod(1:repeatedNodes%numrepnod) = trepnod(1:repeatedNodes%numrepnod)

        print'(A)', "Done finding repeated nodes"
        print'(A,i0)', "Final number of repeated nodes: ",repeatedNodes%numrepnod
        print*

    end function getRepeatedNodes

END MODULE toolbox_tecplot
