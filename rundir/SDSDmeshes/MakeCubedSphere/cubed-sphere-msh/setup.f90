    module setup
    implicit none

    double precision,parameter :: pi = dacos(-1.d0)
    double precision,allocatable,dimension(:) :: XV,YV,ZV
    double precision :: RINLET,ROUTLET
    integer,allocatable,dimension(:,:) :: IVCELL,IC2E,IC2F,connec_c2n
    integer :: NCELL,NVERT,Nradius,Nzonal,NEDGE,NFACE
    integer :: plotnodes,plotcells
    double precision,allocatable :: plotX(:,:)


    end module setup