SUBROUTINE READINPUT

    use setup3d
    IMPLICIT NONE

    include 'mpif.h'

    integer :: I, IOERR
    double precision :: simdays, magDecay
    character(64) :: RestartKey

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
    CLOSE (30)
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
