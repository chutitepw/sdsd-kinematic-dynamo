PROGRAM CHORUS_MHD

    use setup3d

#ifdef _OPENACC
    use openacc
#endif

    IMPLICIT NONE
    include 'mpif.h'

    DOUBLE PRECISION :: t_start_all, t_start_iter, t_finish, t_resolution
    double precision :: t_total, t_iter, tpi

    call MPI_INIT(ierror)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, NPROC, ierror)
    call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierror)

#ifdef _OPENACC
!
! ****** Set the Accelerator device number based on local rank
!
    call MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, &
                             MPI_INFO_NULL, local_comm, ierror)
    call MPI_Comm_rank(local_comm, local_rank, ierror)
    call MPI_Comm_size(local_comm, local_size, ierror)

call execute_command_line("nvaccelinfo")

    devtype = acc_get_device_type()
    devNum = acc_get_num_devices(devtype)
    dev = mod(local_rank, devNum)
    write (*, "(A,I0,A,I0,A)") "Rank ",rank," sees ",devNum," GPUs on its node"
    call acc_set_device_num(dev, devtype)
#endif

    if (rank .eq. 0) t_start_all = mpi_wtime()

    CALL READINPUT

    CALL READ_CELL_DATA

    CALL READ_VRT_DATA

    CALL READ_METIS

    CALL GLOB2LOCAL

    CALL READ_BND_DATA

    CALL connectivity

    CALL CONNECT_BDRY

    CALL MATCHPROC

    CALL MPI_BARRIER(MPI_COMM_WORLD, ierror)

    CALL GETIVCELL_PROC

    CALL MAPINTERFACE

    call reorderproc
!    call write_mpi_info

    CALL getedges

    ! GPU execution starts here

    !$acc enter data copyin(XV,YV,ZV,IBFPROC,IVCELL)
    !$acc enter data copyin(IF2C,IBFPROC)
    CALL init_setup

    if (rank .eq. 0) t_start_iter = mpi_wtime()
    !$acc enter data copyin(IBFINL,IBFOUT)
    CALL iterations

    if (rank .eq. 0) then
        t_finish = mpi_wtime()
        t_resolution = mpi_wtick()

        t_total = t_finish - t_start_all
        t_iter = t_finish - t_start_iter
        tpi = (t_finish - t_start_iter)/iter

        print *, "Total time ", t_total, " seconds,"
        print *, "Time to run iterations ", t_iter, " seconds,"
        print *, "Time per iteration ", tpi, " seconds,"
        print *, "resolution ", t_resolution
        
    end if

    CALL MPI_FINALIZE(IERROR)

END PROGRAM CHORUS_MHD

subroutine write_mpi_info
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: i
    character(16) :: filename

    write(filename,'(a,i1,a)') 'rank',rank,'.out'
    filename = trim(filename)

    open(12,file=filename,status='unknown')

    !write(12,*) "Rank: ",rank
    !write(12,*) "IB      IBFPROC     PROCINT2PROC        PROCINT2F_PROC     IBp"
    !do i = 1,NPROCINT
    !    write(12,'(i3,i13,i17,i22,i8)') IBsav(i),IBFPROC(i),PROCINT2PROC(i),PROCINT2F_PROC(i),i
    !end do

    write(12,*) "Rank ",rank," Communicates with ",NPROCCOMM," processors"
    write(12,*)
    write(12,*) "COMMWITH     COMMWITHIB    COMMWITHIF     NUMBND"
    do i = 1,NPROCCOMM
        write(12,'(i9,i15,i14,i11)') COMMWITH(i),COMMWITHIB(i),IBFPROC(COMMWITHIB(i)),NPROCINTPERPROC(COMMWITH(i))
    end do
    write(12,*)
    write(12,*) "    IB    IF    CommTo    B2B"
    do i = 1,NPROCINT
        write(12,'(i7,i6,i10,i7)') i,IBFPROC(i),PROCINT2PROC(i),B2B(i)
    end do

    ! IF2IBPROC gives the boundary number for a face

    close(12)

!    write(*,*)
!    write(*,*) "Rank: ",rank,"MAXCOMMINT: ",MAXCOMMINT
!    write(*,*)

end subroutine write_mpi_info

subroutine dbg_procintflux(I,IB,nfp,mfp)
    use setup3d
    implicit none
    include 'mpif.h'
    integer, intent(in) :: I,IB,nfp,mfp
    integer :: ic
    character(16) :: filename

    write(filename,'(a,i1,a)') 'procdat',rank,'.out'
    filename = trim(filename)

    open(14,file=filename,position='append')

    write(14,*) "IB: ",IB

!    write(14,*) "Rank ",rank
!    write(14,*)
!    write(14,*) "    IB    Qflc"
!    do i = 1,NPROCINT
!        write(14,*) i,Qflc
!    end do

    close(14)

end subroutine dbg_procintflux

subroutine reorderproc
    use setup3d
    implicit none
    include 'mpif.h'

    integer :: REQHANDLE(NPROC - 1), ISTAT(MPI_STATUS_SIZE, NPROC - 1)
    integer :: combarr(NPROCINT,5),srtmp(5),PROCRBUF1(MAXPROCINT,NPROC),PROCSBUF1(MAXPROCINT)
    integer :: i,chk,MLENGTH,M,IB,count,tag,maxcommintloc
    
    allocate(IBsav(NPROCINT))
    allocate(NPROCINTPERPROC(0:NPROC-1))
    allocate(B2B(NPROCINT))

    ! initialize the combined array
    do i = 1,NPROCINT
        combarr(i,1) = i
    end do
    combarr(:,2) = IBFPROC
    combarr(:,3) = PROCINT2PROC
    combarr(:,4) = PROCINT2F_PROC

    MLENGTH = MAXPROCINT

    ! send data about boundaries that touch
    count = 0
    PROCSBUF1 = 0
    PROCRBUF1 = 0
    DO I = 1, NPROC
        IF (I .EQ. RANK + 1) THEN
            CYCLE
        ELSE
            count = count + 1
            TAG = I*NPROC + RANK + 1
            CALL MPI_IRECV(PROCRBUF1(1, I), MLENGTH, MPI_INTEGER, I - 1, &
                           TAG, MPI_COMM_WORLD, REQHANDLE(count), IERROR)
        END IF
    END DO

    DO I = 1, NPROC
        IF (I .EQ. RANK + 1) THEN
            CYCLE
        ELSE
            M = 1
            DO IB = 1, NPROCINT
                PROCSBUF1(M) = IBFPROC(IB)
                M = M + 1
            END DO
        END IF

        TAG = (rank + 1)*NPROC + I
        CALL MPI_SEND(PROCSBUF1, MLENGTH, MPI_INTEGER, I - 1, TAG, &
                      MPI_COMM_WORLD, IERROR)
    END DO

    CALL MPI_WAITALL(NPROC - 1, REQHANDLE, ISTAT, IERROR)

    do i = 1, NPROCINT
        chk = 0
        do IB = 1, MAXPROCINT
            if (combarr(i,4).eq.PROCRBUF1(IB,combarr(i,3)+1)) then
                combarr(i,5) = IB
                chk = 1
            end if
        end do
        if (chk.eq.0) write(*,*) 'err'
    end do

    ! First, order by PROCINT2PROC from least to greatest
    chk = 0
    do while (chk.ne.1)
        do i = 1,NPROCINT-1
            if(combarr(i,3).gt.combarr(i+1,3)) then
                srtmp(:) = combarr(i,:)
                combarr(i,:) = combarr(i+1,:)
                combarr(i+1,:) = srtmp(:)
                chk = 1
            end if
        end do
        if (chk.eq.1) then
            chk = 0
        else
            chk = 1
        end if
    end do      ! Bubble Sort sorting algorithm

    ! Then, if rank of bounding processor is less than rank of current processor, order by b2b from least to greatest for that processor
    chk = 0
    do while (chk.ne.1)
        do IB = 1,NPROCINT-1
            if((combarr(IB,3).lt.rank).and.(combarr(IB+1,3).eq.combarr(IB,3))) then
                if(combarr(IB,5).gt.combarr(IB+1,5)) then
                    srtmp(:) = combarr(IB,:)
                    combarr(IB,:) = combarr(IB+1,:)
                    combarr(IB+1,:) = srtmp(:)
                    chk = 1
                end if
            end if
        end do
        if (chk.eq.1) then
            chk = 0
        else
            chk = 1
        end if
    end do      ! Bubble Sort sorting algorithm

    ! Save the number of interfaces per proc
    NPROCINTPERPROC(:) = 0
    do i = 1,NPROCINT
        NPROCINTPERPROC(combarr(i,3)) = NPROCINTPERPROC(combarr(i,3)) + 1
    end do
    !$acc enter data copyin(NPROCINTPERPROC)

    ! Save the max number of interfaces shared between procs
    maxcommintloc = maxval(NPROCINTPERPROC)
    CALL MPI_ALLREDUCE(maxcommintloc, MAXCOMMINT, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, IERROR)

    ! Save the number of processors the current proccessor is touching
    if(NPROC.ne.1) then
        NPROCCOMM = 1
        do i = 1,NPROCINT-1
            if(combarr(i,3).ne.combarr(i+1,3)) NPROCCOMM = NPROCCOMM + 1
        end do
    else
        NPROCCOMM = 0
    end if

    ! Save which processors to communicate with and
    ! save boundary number for first face of each new processor
    count = 1
    if(NPROC.ne.1) then
        allocate(COMMWITH(NPROCCOMM))
        allocate(COMMWITHIB(NPROCCOMM))
        COMMWITH(1) = combarr(1,3)
        COMMWITHIB(1) = 1
        do IB = 1,NPROCINT-1
            if(combarr(IB,3).ne.combarr(IB+1,3)) then
                count = count + 1
                COMMWITH(count) = combarr(IB+1,3)
                COMMWITHIB(count) = IB+1
            end if
        end do
    end if
    !$acc enter data copyin(COMMWITH,COMMWITHIB)

    IBFPROC = combarr(:,2)

    ! send data about boundaries that touch
    count = 0
    PROCSBUF1 = 0
    PROCRBUF1 = 0
    DO I = 1, NPROC
        IF (I .EQ. RANK + 1) THEN
            CYCLE
        ELSE
            count = count + 1
            TAG = I*NPROC + RANK + 1
            CALL MPI_IRECV(PROCRBUF1(1, I), MLENGTH, MPI_INTEGER, I - 1, &
                           TAG, MPI_COMM_WORLD, REQHANDLE(count), IERROR)
        END IF
    END DO

    DO I = 1, NPROC
        IF (I .EQ. RANK + 1) THEN
            CYCLE
        ELSE
            M = 1
            DO IB = 1, NPROCINT
                PROCSBUF1(M) = IBFPROC(IB)
                M = M + 1
            END DO
        END IF

        TAG = (rank + 1)*NPROC + I
        CALL MPI_SEND(PROCSBUF1, MLENGTH, MPI_INTEGER, I - 1, TAG, &
                      MPI_COMM_WORLD, IERROR)
    END DO

    CALL MPI_WAITALL(NPROC - 1, REQHANDLE, ISTAT, IERROR)

    chk = 0
    do i = 1, NPROCINT
        do IB = 1, MAXPROCINT
            if (combarr(i,4).eq.PROCRBUF1(IB,combarr(i,3)+1)) then
                combarr(i,5) = IB
                chk = 1
            end if
        end do
        if (chk.eq.0) write(*,*) 'err'
    end do

    IBsav = combarr(:,1)
    IBFPROC = combarr(:,2)
    PROCINT2PROC = combarr(:,3)
    PROCINT2F_PROC = combarr(:,4)
    B2B = combarr(:,5)

end subroutine reorderproc
