SUBROUTINE READINPUT

    use setup3d
    IMPLICIT NONE

    include 'mpif.h'

    integer :: I, IOERR
    double precision :: simdays, magDecay
    character(64) :: RestartKey
    character(256) :: frline

    OPEN (30, FILE='QUAD.INP')
    READ (30, *)
    READ (30, *)
    READ (30, *) NAMECEL
    READ (30, *) NAMEVRT
    READ (30, *) NAMEBND
    READ (30, *) METIS_CELL
    READ (30, *)
    READ (30, *) N
    READ (30, *)
    READ (30, *) k_stage
    READ (30, *) dt
    READ (30, *) simdays
    READ (30, *) 
    READ (30, *) magDecay
    READ (30, *) wspd
    READ (30, *) alpha
    READ (30, *)
    READ (30, *) restart
    READ (30, *) restart_ord
    READ (30, *) RestartKey
    READ (30, *)
    READ (30, *) repiter
    READ (30, *) NRE
    READ (30, *) writedays
    READ (30, *)
    READ (30, *) initmag_tor
    READ (30, *) initmag_pol
    READ (30, *)
    READ (30, *) flatteneta
    READ (30, *) bndperturb
    READ (30, *) plbp
    READ (30, *) plbw
    READ (30, *) pubp
    READ (30, *) pubw
    READ (30, *)
    READ (30, *) pertType
    READ (30, *) placementType
    READ (30, *) t_p
    READ (30, *) t_s
    READ (30, *) BphiL
    READ (30, *) BphiH
    READ (30, *) BphiL_pertcenter
    READ (30, *) BphiH_pertcenter

    ! ---- optional block: FR-BR2 scheme, sub-iterative divergence cleaning,
    !      implicit time stepping.  Input files without this block run the
    !      original SD-BR1 scheme with explicit Runge-Kutta time stepping.
    ! (the block starts at the first line that contains the key 'FR-BR2')
    IOERR = 0
    do while (IOERR .eq. 0)
        READ (30, '(A)', IOSTAT=IOERR) frline
        if (IOERR .eq. 0) then
            if (index(frline, 'FR-BR2') .gt. 0) exit
        end if
    end do
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) ischeme
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) br2_eta
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) restart_sdpts
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR)
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) dc_freq
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) dc_trig
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) dc_tol
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) dc_maxit
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR)
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) itime
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) im_newtontol
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) im_krylovtol
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) im_krylov
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) im_restart
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) im_precond
    if (IOERR .eq. 0) READ (30, *, IOSTAT=IOERR) im_pcrebuild
    CLOSE (30)

    if (ischeme .ne. 1) then
        if ((dc_freq .gt. 0 .or. itime .ne. 0) .and. rank .eq. 0) then
            print *, 'divergence cleaning sub-iterations and implicit time stepping need ischeme = 1 (FR-BR2);'
            print *, 'both are switched off for this SD-BR1 run'
        end if
        dc_freq = 0
        itime = 0
    end if
    if (rank .eq. 0) then
        if (ischeme .eq. 1) then
            print *, 'Spatial scheme: flux reconstruction (g_DG) + BR2'
        else
            print *, 'Spatial scheme: spectral difference + BR1'
        end if
        if (itime .eq. 1) print *, 'Time stepping: implicit trapezoidal rule (JFNK-GMRES)'
        if (itime .eq. 2) print *, 'Time stepping: ESDIRK2(1)3L[2]SA (JFNK-GMRES)'
    end if
    !$acc update device(N,alpha,wspd)
    !$acc update device(flatteneta,bndperturb,pertType)
    !$acc update device(plbp,plbw,pubp,pubw)

    secondsInDay = 86400d0
    !$acc update device(secondsInDay)

    if (magDecay .le. epsilon(magDecay)) then
        magDecayInv = 0d0
    else
        magDecayInv = 1d0/(magDecay*365d0*secondsInDay)
    end if
    !$acc update device(magDecayInv)

    if (BphiL .lt. 0d0) then
        BphiL = 4d4
    end if
    if (BphiH .lt. 0d0) then
        BphiH = 1.4d5
    else if (BphiH .eq. 0d0) then
        BphiH = huge(BphiH)
    end if
    !$acc update device(BphiL, BphiH)

    if (BphiL_pertcenter .lt. 0d0) then
        BphiL_pertcenter = initmag_tor !1d4
    end if
    if (BphiH_pertcenter .le. 0d0) then
        BphiH_pertcenter = huge(BphiH_pertcenter)
    end if

    write(NAMERESTART, '(A,A,A)') './RF/restart.',trim(RestartKey),'.dat'
    ! write(BMRrestartName, '(A,A,A)') './RF/spotRestart.',trim(RestartKey),'.dat'

    MAXITER = ceiling(simdays*secondsInDay/dt)
    writeiter = floor(writedays*secondsInDay/dt)

    if (rank .eq. 0) then
        print *, "Simulating for ", MAXITER, " iterations"
        print *, "Writing every ", writeiter, " iterations"
    end if

END SUBROUTINE READINPUT
