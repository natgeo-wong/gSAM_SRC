! Set the domain dimensionality, size and number of subdomains.

module domain

    integer, parameter :: COL1 = 1   ! = 0 for single column run, and 1 otherwise
    integer, parameter :: YES3D = 1  ! Domain dimensionality: 1 - 3D, 0 - 2D

    integer, parameter :: nx_gl = 64 ! Number of grid points in X
    integer, parameter :: ny_gl = 64 ! Number of grid points in X
    integer, parameter :: nz_gl = 64 ! Number of pressure (scalar) levels
    integer, parameter :: nsubdomains_x  = 8 ! No of subdomains in x
    integer, parameter :: nsubdomains_y  = 4 ! No of subdomains in y

!------------------------------------------------------------------------------------- 

    ! define # of points in x and y direction to average for 
    !   output relating to statistical moments.
    ! For example, navgmom_x = 8 means the output will be   
    !  8 times coarser grid than the original.
    ! If don't wanna such output, just set them to -1 in both directions. 
    ! See Changes_log/README.UUmods for more details.

    integer, parameter :: navgmom_x = -1 
    integer, parameter :: navgmom_y = -1 
    integer, parameter :: ncoars_x = 8 
    integer, parameter :: ncoars_y = 8

    integer, parameter :: ntracers = 0 ! number of transported tracers (dotracers=.true.)

    ! integer, parameter :: nz_ocn = 100 ! Number of ocean scalar levels
    ! integer, parameter :: nz_ocn = 48 ! Number of ocean scalar levels
    ! integer, parameter :: nz_ocn = 4 ! Number of ocean scalar levels

    ! integer, parameter :: ocn_ntracers = 0 ! number of transported tracers (dotracers=.true.) in ocean

end module domain
