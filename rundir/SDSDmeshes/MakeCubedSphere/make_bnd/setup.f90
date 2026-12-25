    MODULE setup
    ! ========================= Grid Variables
    INTEGER :: NCELL,NVERT,NFACE,NEDGE
    INTEGER,PARAMETER :: scale = 100000000.D0
    INTEGER :: MAXFACE
    DOUBLE PRECISION,ALLOCATABLE :: XV(:),YV(:),ZV(:)
    DOUBLE PRECISION,ALLOCATABLE :: XV20(:,:),YV20(:,:),ZV20(:,:)
    DOUBLE PRECISION :: ax, ax_, ay, ay_, az, az_, Rsphere
    ! connectivity
    INTEGER,ALLOCATABLE :: IVCELL(:,:),IC2F(:,:),IF2C(:,:),IF2V(:,:),&
    IF2C_tmp(:,:),IF2V_tmp(:,:),IVEDGE(:,:),IC2E(:,:)
    ! ========================== Grid Variables for new level
    INTEGER :: NVERTn
    DOUBLE PRECISION,ALLOCATABLE :: XVn(:),YVn(:),ZVn(:)
    ! ========================= MESH FILE NAME
    character(64) :: NAMECEL,NAMEVRT,NAMEVRT20
    ! ========================= specified const
    DOUBLE PRECISION,PARAMETER :: pi = 3.14159265359d0
    integer :: transfinite_mapping
    double precision :: rin, rout

    END MODULE setup
