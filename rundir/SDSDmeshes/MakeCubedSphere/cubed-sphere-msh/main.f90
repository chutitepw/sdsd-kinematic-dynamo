    PROGRAM cubed_sphere_mesh
    use setup
    implicit none

    call read_input    
    call create_init_hex

    ! call test_transfinite
    call connectivity
    call getedges
    call refine
    call tecplotter
    call write_cell_data
    call write_vrt_data

    END PROGRAM cubed_sphere_mesh