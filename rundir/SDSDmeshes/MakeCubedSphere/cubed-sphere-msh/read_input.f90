    subroutine read_input
    use setup
    implicit none

    OPEN(30,FILE='QUAD.INP')
        READ(30,*)
        READ(30,*)
        READ(30,*) RINLET
        READ(30,*) ROUTLET
        READ(30,*)
        READ(30,*) Nradius
        READ(30,*) Nzonal
    CLOSE(30)

    end subroutine read_input