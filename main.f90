!-----------------------------------------------------------------------
! PROGRAM: BEM_AXIS_EP (Axisymmetric Elastoplastic BEM)
!> @brief Solves axisymmetric elastic and elastoplastic problems in the
!>        (r, z) meridian plane using continuous 3-node quadratic
!>        boundary elements and quadratic domain cells (6-node triangles
!>        and 8-node quadrilaterals).
!-----------------------------------------------------------------------
program BEM_AXIS_EP
    use data_mod
    use io_mod
    use assembly_mod
    use solver_mod
    implicit none

    character(len=256) :: FILEIN, FILEOUT
    integer :: NARG
    real    :: D

    ! Assign unit numbers for input and output files
    INP = 15
    IPR = 16
    IP1 = 17
    IP2 = 18
    IP3 = 19
    IP4 = 20

    ! Default input/output filenames (overridable via CLI arguments)
    FILEIN  = 'eq12cb.dat'
    FILEOUT = 'eq12cb.out'
    NARG    = command_argument_count()
    if (NARG >= 1) call get_command_argument(1, FILEIN)
    if (NARG >= 2) call get_command_argument(2, FILEOUT)

    open(INP, file=trim(FILEIN),  status='OLD')
    open(IPR, file=trim(FILEOUT), status='UNKNOWN') ! General output report
    open(IP1, file='dpbou.dat',   status='UNKNOWN') ! Boundary displacements
    open(IP2, file='dpint.dat',   status='UNKNOWN') ! Internal displacements
    open(IP3, file='stbou.dat',   status='UNKNOWN') ! Boundary stresses & plastic strain
    open(IP4, file='stint.dat',   status='UNKNOWN') ! Internal stresses & plastic strain

    ! 1. Read data and dynamically allocate arrays
    call INPUTEQ()

    ! 2. Compute axisymmetric G and H matrices and form system (A * X = F)
    call GHMATEQ()

    ! 3. Solve elastic boundary system of equations via LAPACK DGESV
    call SLNPD(H, FI, D, NN, NX, IPR)

    ! 4. Compute elastic displacements, stresses, and coupling matrices at boundary & interior
    call INTEREQ()

    ! 5. Assemble axisymmetric initial-stress cell matrices and solve elastoplasticity
    if (NCELL > 0) then
        call NL_COEFS()
        call NL_SOLVE()
    end if

    ! 6. Print results at boundary nodes and internal points
    call OUTPTEQ()

    ! 7. Deallocate dynamic memory and close files
    call deallocate_arrays()

    close(INP)
    close(IPR)
    close(IP1)
    close(IP2)
    close(IP3)
    close(IP4)

end program BEM_AXIS_EP
