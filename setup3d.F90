MODULE setup3d

#ifdef _OPENACC
    use openacc
#endif

    IMPLICIT NONE

    !-----------------MPI related variable------------------
    integer :: size, rank, ierror, NPROC

#ifdef _OPENACC
    integer :: dev, devNum, local_rank, local_comm, local_size, ierr
    integer(acc_device_kind) :: devtype
#endif

    !---------------Prescribed Velocity---------------------
    double precision, allocatable, dimension(:,:,:,:,:) :: preUsp, preUifp, preUjfp, preUkfp
    double precision, allocatable, dimension(:,:,:,:) :: etasp, etaifp, etajfp, etakfp
    double precision, allocatable, dimension(:,:,:,:,:) :: bgfUsp, bgfUifp, bgfUjfp, bgfUkfp

    double precision, allocatable :: divVsp(:,:,:,:)

    !-----------------------FILE NAME------------------------
    character(64) :: NAMECEL, NAMEVRT, NAMEBND, METIS_CELL, NAMEVRT20, SpotDataFile

    !-------------Connectivity and grid variables------------
    ! global
    integer :: NCELLGLOB, NVERTGLOB, NBOUNDEFINED
    integer, allocatable :: IVGCELLG(:, :), IVGBOUN(:, :)
    character(8), allocatable :: IBOUNTYPE(:)
    double precision, allocatable :: XVG(:), YVG(:), ZVG(:)

    ! local
    integer :: NCELL, NVERT, NFACE, NCELLTOT, NEDGE, NBOUN
    integer :: NINTER, NINLET, NOUTLET, NSYMP, NWALL, NPROCINT, NPRES, NWALM, NCYCLIC, &
               NCYCLOC, NCYCREM
    integer :: MAXPROCINT, MAXCYCREM
    integer, allocatable :: IBFINTER(:)
    integer, allocatable :: IVCELL(:, :), IC2F(:, :), IF2V(:, :), IF2C(:, :), IC2E(:, :)
    integer, allocatable :: ICVERT(:), ICVSTA(:)
    INTEGER, DIMENSION(6, 4) :: IVFACE
    integer, allocatable :: IC2PROC(:)
    integer, allocatable :: ICG2IC(:), IC2ICG(:), IV2IVG(:), IVG2IV(:)
    double precision, allocatable :: XV(:), YV(:), ZV(:)
    double precision, allocatable :: xxf_cell(:, :, :)
    integer, allocatable :: PROCSBUF(:), PROCRBUF(:, :), PROCINT2PROC(:), PROCINT2F_PROC(:), &
                            CYCREM2PROC(:), CYCREM2F_PROC(:)
    double precision, allocatable :: CYCRSBUF(:), CYCRRBUF(:, :)
    integer :: NPAIR
    integer, allocatable :: CYC2FPAIR(:, :), mapcl(:, :, :, :)

    ! Better MPI
    integer, allocatable :: IBsav(:), NPROCINTPERPROC(:), B2B(:), COMMWITH(:), COMMWITHIB(:)
    integer :: MAXCOMMINT, NPROCCOMM

    !-----------conserved variables and flux variables-------------
    integer, parameter :: numv = 4
    double precision, allocatable, dimension(:, :, :, :, :) :: Q, F1, G2, H3, Fv1, Gv2, Hv3, resid
    double precision, allocatable, dimension(:, :, :, :, :) :: Qvfi, Qvfj, Qvfk
    double precision, allocatable, dimension(:, :, :, :, :, :) :: nablaQs, nablaQvfi, nablaQvfj, nablaQvfk
    double precision, allocatable, dimension(:, :, :, :) :: dedxi, dedeta, dedbeta

    !-----------pre-specifiy RK variables------------------
    double precision, allocatable, dimension(:, :, :, :, :) :: Qk0, Qka, Qkb
    double precision, pointer, dimension(:, :, :, :, :):: qj0, qj2, qj3, resid0

    !---------------------coordinate related--------------------
    double precision, allocatable, dimension(:, :, :, :, :)::XXsolu, XXfluxi, XXfluxj, XXfluxk
    double precision, allocatable, dimension(:, :, :, :) :: Jac
    double precision, allocatable, dimension(:, :, :, :, :, :) :: S1, S2, S3
    double precision, allocatable, dimension(:, :, :, :, :) :: dmdxs, dmdxf1, dmdxf2, dmdxf3
    integer :: CURVE_WALL

    !---------------------SD Method related---------------------
    integer :: N
    double precision, allocatable, dimension(:) :: Xs, Xf
    double precision, allocatable, dimension(:, :) :: Lmat, Mmat
    !$acc declare create(N,Xs,Xf)

    !-----------------------Time Marching-----------------------
    double precision :: ctime, dt
    integer :: k_stage, MAXITER, iter, iterinday

    !---------------------MAP POINT-----------------------------
    integer, allocatable :: Gfp2Lfp(:, :, :, :), map1(:, :, :, :), map2(:, :, :, :)

    !--------------------CONNECT BOUNDARY-----------------------
    integer, allocatable :: BOUNFACEINDEX(:)
    integer, allocatable :: IBFINL(:), IBFOUT(:), IBFSYMP(:), IBFWAL(:), IBFPROC(:), IF2IBPROC(:), &
                            IBFPRES(:), IBFWALM(:), IBFCYC(:), IBFCYCLOC(:), IBFCYCREM(:), IF2IBCYCREM(:)

    !--------------------Gauss Integration----------------------
    double precision, allocatable :: G_omega(:), G_psi(:)
    double precision, allocatable :: JacGa(:, :, :, :), rhoGa(:,:,:,:)
    double precision, allocatable :: JacGas(:, :, :), coorGas(:,:,:,:)

    !------------------------BND KIND---------------------------
    double precision, parameter :: tolCYC = 1d-6

    !--------------------const parameter------------------------
    double precision, parameter :: pi = 3.141592653589793238d0
    double precision, parameter :: lambda = -2.d0/3.d0
    double precision, parameter :: prandt = 0.72d0

    !--------------------inflow parameter-----------------------
    double precision :: rinf, pinf, uinf, vinf, winf
    !!$acc declare create(rinf)

    !---------------------viscous related-------------------------
    integer :: vismode

    !-------------------divergence cleaning--------------------
    ! double precision, allocatable, dimension(:, :, :, :) :: divBs, divBfi, divBfj, divBfk
    double precision :: alpha, umax, umax_g, wspd!, c_h
    !$acc declare create(alpha, umax_g, wspd)!, c_h)

    !------------------------restart------------------------------
    integer, allocatable :: PROC_NCELL(:)
    integer :: restart, restart_ord
    double precision, allocatable, dimension(:) :: Xs_r, Xf_r
    character(64) :: NAMERESTART, BMRrestartName

    !----------------------post_processing------------------------
    integer :: NRE, plotnodes, plotcells, writeiter
    double precision :: writedays
    integer, allocatable :: gnumcell(:, :, :, :), connec_c2n(:, :), &
                            gnode_factor(:), gnumnode(:, :, :, :), isfacenod(:), &
                            gfacenode(:, :, :), isedgenod(:), gedgenode(:, :), PROC_plotnodes(:), &
                            PROC_plotcells(:)
    double precision, allocatable :: plotX(:, :), plotQ(:, :), mach3d(:)

    !!! does not need cyclic faces in the solar dynamo
    double precision, parameter :: DXCYCL = 10d5
    double precision, parameter :: DYCYCL = 10d5
    double precision, parameter :: DZCYCL = 10d5

    !---------------------INITIAL CONDITION---------------------
    double precision, parameter :: sunM = 1.98891d33
    double precision, parameter :: sunG = 6.67d-8
    double precision, parameter :: omega_rigid = 8.1d-5
    double precision, parameter :: gam = 1.6666666666666666666666666666666666667d0
    ! double precision, parameter :: RINLET = 480.033d0*1.0d8
    ! double precision, parameter :: ROUTLET = 695.7d0*1.0d8
    double precision :: RINLET, ROUTLET
    !$acc declare create(ROUTLET)
    double precision, parameter :: constL = -3.846d36
    double precision, parameter :: constheati = -1.d0
    double precision, parameter :: R_const = 1.4d8
    double precision, parameter :: Cp = 3.5d8
    double precision, allocatable, dimension(:, :, :, :) :: gR, radCfi, radCfj, radCfk

    ! double precision :: rtpc(3), velrad0, rtpci(3)
    ! !$acc declare create(rtpc, velrad0, rtpci)

    double precision, allocatable, dimension(:,:) :: BMRperturbation, rtpci
    integer :: numpert, numpertNH, numpertSH, placementType
    double precision :: muBMR, sigmaBMR

    integer :: eqntype
    double precision :: sigma, magDecayInv, initmag_tor, initmag_pol
    !!$acc declare create(eqntype, sigma)
    !$acc declare create(magDecayInv)

    integer :: repiter, pdfLength
    double precision :: currentDay, secondsInDay, nextBMR_NH, nextBMR_SH,  t_p, t_s, deltaT_total
    double precision :: deltaT_total_NH, deltaT_total_SH
    double precision, allocatable :: pdelta(:),probIND(:)
    !$acc declare create(secondsInDay)

    integer :: flatteneta, bndperturb, pertType
    !$acc declare create(flatteneta, bndperturb, pertType)

    ! stuff for steady state solution
    integer :: ssmaxiter, usess, ssrepiter
    double precision :: ssresidmin, ssdt, ssdamp, divBfirst, divBstop
    !!$acc declare create(ssdt, ssdamp)

    double precision :: Bphi_max_NH_global, RTP_max_NH(3), Bphi_max_SH_global, RTP_max_SH(3)
    !$acc declare create(Bphi_max_NH_global, RTP_max_NH, Bphi_max_SH_global, RTP_max_SH)

    double precision :: BphiL, BphiH, BphiL_pertcenter, BphiH_pertcenter, plbp, plbw, pubp, pubw
    !$acc declare create(BphiL,BphiH,plbp,plbw,pubp,pubw)

    integer, allocatable, dimension(:, :, :, :) :: valid_randPos_NH, valid_randPos_SH
    integer :: valid_points_NH, valid_points_SH
    integer, allocatable, dimension(:) :: valid_proc_NH, valid_proc_SH

    !---------- Flux Reconstruction (g_DG) + Bassi-Rebay II ----------
    ! ischeme = 0 : spectral difference + BR1 (original scheme)
    ! ischeme = 1 : flux reconstruction with g_DG correction functions + BR2
    integer :: ischeme = 0
    double precision :: br2_eta = 6d0          ! BR2 penalty factor eta_f (>= 6 faces of a hexahedron)
    integer :: restart_sdpts = 0               ! 1: restart file holds SD (Chebyshev-Gauss) solution points
    integer, parameter :: frnvx = 3 + numv + 3*numv   ! largest number of values exchanged per face point
    ! 1D operators on the N Gauss-Legendre solution points of [0,1]
    double precision, allocatable :: frD(:, :)   ! frD(i,r) = h_r'(xi_i)
    double precision, allocatable :: frL0(:), frL1(:)   ! h_r(0), h_r(1)
    double precision, allocatable :: frgL(:), frgR(:)   ! g_L'(xi_i), g_R'(xi_i)  (Radau / g_DG)
    double precision, allocatable :: frw(:)             ! Gauss-Legendre weights on [0,1]
    ! geometry
    double precision, allocatable :: frSs(:, :, :, :, :, :)  ! (3,3,N,N,N,NCELL)  |J| grad(xi_d) at the SPs
    double precision, allocatable :: frcl(:, :, :, :, :)     ! (3,N,N,6,NCELL)    BR2 face-lifting vector of each face point
    double precision, allocatable :: frclr(:, :, :, :)       ! (3,N,N,NPROCINT)   same, of the remote cell
    ! work arrays
    double precision, allocatable :: frFc(:, :, :, :, :)     ! (numv,N,N,6,NCELL) common transformed flux
    double precision, allocatable :: frdQ(:, :, :, :, :)     ! (numv,N,N,6,NCELL) Qcom - Qown
    double precision, allocatable :: frFd(:, :, :, :, :, :)  ! (numv,3,N,N,N,NCELL) discontinuous transformed flux
    double precision, allocatable :: frsb(:, :, :, :), frrb(:, :, :, :)   ! (frnvx,N,N,NPROCINT) send / receive
    double precision, allocatable :: frtemp(:), frRBUF(:, :)

    !---------- sub-iterative (conjugate gradient) divergence cleaning ----------
    integer :: dc_freq = 0                     ! check every dc_freq iterations (0 = off)
    integer :: dc_maxit = 20                   ! cap K on the CG sub-iterations
    double precision :: dc_trig = 0d0          ! clean when RMS(div B) exceeds this
    double precision :: dc_tol = 0d0           ! stop when RMS(div B) falls below this
    double precision, allocatable, dimension(:, :, :, :, :) :: dcr, dcp, dcq, dcy
    double precision, allocatable, dimension(:, :, :, :) :: dcd, dcdp
    double precision, allocatable :: dcdy(:, :, :, :, :)     ! (3,N,N,6,NCELL) face jump / face adjoint

    !---------- implicit time stepping (JFNK, block-Jacobi GMRES) ----------
    ! itime = 0 : explicit Runge-Kutta selected by k_stage
    ! itime = 1 : implicit trapezoidal rule (2nd order, A-stable)
    ! itime = 2 : ESDIRK2(1)3L[2]SA (2nd order, L-stable, stiffly accurate)
    integer :: itime = 0
    integer :: im_maxnewton = 4, im_krylov = 30, im_restart = 4
    integer :: im_precond = 1                  ! 0: none, 1: element block Jacobi
    integer :: im_pcrebuild = 0                ! rebuild the frozen preconditioner every n steps (0 = never)
    integer :: im_linear = 1                   ! 1: residual is linear in Q (kinematic dynamo): exact matvec
    double precision :: im_newtontol = 1d-8, im_krylovtol = 1d-3
    integer, parameter :: im_pk = kind(1.0)    ! storage precision of the block-Jacobi inverses
    real(im_pk), allocatable :: imPinv(:, :, :)              ! (nb,nb,NCELL), nb = numv*N**3
    integer, allocatable :: imcolor(:)
    integer :: imncolor = 0, im_nkrylov_tot = 0, im_nnewton_tot = 0, im_nsolve_tot = 0
    double precision :: im_pc_gdt = -1d0       ! gamma*dt the preconditioner was built for
    double precision, allocatable, dimension(:, :, :, :, :) :: imQ0, imQs, imrhs, imdu, imw, imz, imR0
    double precision, allocatable :: imV(:, :, :, :, :, :)   ! Krylov basis
    double precision, allocatable :: imK(:, :, :, :, :, :)   ! stage derivatives

END MODULE setup3d

