    PROGRAM local_mesh_refinement

    use setup
    IMPLICIT NONE

    CALL READ_INPUT
    CALL READ_CELL_DATA
    CALL READ_VRT_DATA
    ! CALL REORDER
    CALL connectivity
    CALL write_metis
    CALL write_cell_data
    CALL write_vrt_data
    CALL write_bnd_data
    CALL tecplotter

    END PROGRAM local_mesh_refinement
