! Positive blocked quadrature with fast MQCPack-backed GTO evaluation.
program noCaps_to_withCaps
!==============================================================================
!   Smooth Voronoi CAP integral generator
!
!   Reference: Sommerfeld & Ehara, J. Chem. Theory Comput. 11, 4627 (2015),
!   "Complex Absorbing Potentials with Voronoi Isosurfaces Wrapping Perfectly
!   around Molecules".  Smooth Voronoi-CAP (eqs. 6-8):
!       d_a     = |r - R_a|  (or max(0, |r - R_a| - s_vdW * R_vdW,a) with --vdw_shift)
!       w_a     = 1 / (d_a^2 - d_min^2 + a^2)^2, a = 1 a0 in paper
!       r_WA    = sqrt( sum_a w_a d_a^2 / sum_a w_a )
!       W(r)    = profile(max(0, r_WA - r_cut))
!
!   Supported radial profiles (--profile):
!       quadratic      : max(0, r_WA - r_cut)^2                         [default]
!       cubic          : max(0, r_WA - r_cut)^3
!       quartic        : max(0, r_WA - r_cut)^4
!       power          : max(0, r_WA - r_cut)^p  (--power p, p >= 1)
!       capped         : min(W_max, max(0, r_WA - r_cut)^2)             [Krause-Schlegel]
!       manolopoulos   : Manolopoulos (JCP 117, 9552, 2002) eq. 17,
!                        regularized/clamped at x <= 0.95*c on width L
!
!   Positivity-preserving grid strategy:
!     All contracted AOs (s, p, d, f, g, h, i; Cartesian & real-pure) use the
!     same positive quadrature (default: MQCPack atom-centered Becke-1988 grid):
!       - Lebedev angular grid: built-in MQCPack rules (<=2030) or supplied/auto-
!         discovered lebedev/lebedev_<N>.txt tables (up to 5810)
!       - Radial rule: finite Gauss-Legendre on [r_min, r_max] (default),
!         semi-infinite mapped Gauss-Legendre (--mapped_radial), or equidistant
!         composite Simpson (--equidistant_radial)
!
!   Automatic parameter selection (overridable by hand):
!       - r_min : 0 bohr (manual: --r_min)
!       - r_max : basis-tail extent estimate (manual: --r_max)
!       - r_cut : pilot Becke-grid electron density tail quantile if a real
!                 RHF/ROHF/UHF density is present in the .mat file, else
!                 geometric fallback (manual: --r_cut)
!
!   The CAP magnitude prefactor -i*eta is applied downstream (e.g. by TDCIS or
!   SNOWMAN); this generator produces real, symmetric, PSD, eta-independent W.
!
!   Authors: L. M. Thompson, A. M. Kinyua, & P. D. Simpson, Louisville KY, 2023-2026
!==============================================================================

    use mqc_gaussian
    use mqc_general, only: MQC_BlasInt, angPBohr
    use mqc_integrals, only: mqc_gtoBasisSet, MQC_CGTF_REAL_PURE, &
        setup_quadrature_gauss_legendre1d, setup_quadrature_gauss_legendre_semi_infinite, &
        setup_lebedev_angular_grid, lebedevRuleIsSupported, &
        molecular_quadrature_grid, gridBeckeMolecular, becke1988_radii_from_atomic_numbers
    use iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use omp_lib

    implicit none

    ! Explicit BLAS interfaces for -Wimplicit-interface safety and LP64/ILP64 portability.
    interface
        subroutine dsyrk(uplo, trans, n, k, alpha, a, lda, beta, c, ldc)
            import :: real64, MQC_BlasInt
            character(len=1), intent(in) :: uplo, trans
            integer(kind=MQC_BlasInt), intent(in) :: n, k, lda, ldc
            real(kind=real64), intent(in) :: alpha, beta
            real(kind=real64), intent(in) :: a(lda, *)
            real(kind=real64), intent(inout) :: c(ldc, *)
        end subroutine dsyrk

        subroutine dsymm(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: real64, MQC_BlasInt
            character(len=1), intent(in) :: side, uplo
            integer(kind=MQC_BlasInt), intent(in) :: m, n, lda, ldb, ldc
            real(kind=real64), intent(in) :: alpha, beta
            real(kind=real64), intent(in) :: a(lda, *), b(ldb, *)
            real(kind=real64), intent(inout) :: c(ldc, *)
        end subroutine dsymm
    end interface

    ! Zero-allocation precomputed shell representation copied from MQCPack's MQC_gtoBasisSet.
    type :: fast_shell_t
        integer(int64) :: n_prim = 0, n_cart = 0, n_basis = 0, l_ang = 0, ao_start = 0, ao_end = 0
        logical :: is_pure = .false.
        real(real64) :: center(3) = 0.0_real64
        real(real64) :: r2_cutoff = huge(1.0_real64)
        real(real64), allocatable :: alpha(:)
        real(real64), allocatable :: eff_coeff(:,:)   ! (n_prim, n_cart) = primitiveNorm * coefficient
        integer(int64), allocatable :: l_arrays(:,:)  ! (3, n_cart)
        real(real64), allocatable :: c2b_t(:,:)       ! (n_basis, n_cart) = transpose(cartesianToBasis)
    end type fast_shell_t

    type :: fast_basis_t
        integer(int64) :: n_shells = 0, n_basis = 0, max_prim = 0, max_cart = 0, max_l = 0
        type(fast_shell_t), allocatable :: shells(:)
    end type fast_basis_t

    integer(int64), parameter :: PROFILE_QUADRATIC    = 1_int64
    integer(int64), parameter :: PROFILE_POWER        = 2_int64
    integer(int64), parameter :: PROFILE_CAPPED       = 3_int64
    integer(int64), parameter :: PROFILE_MANOLOPOULOS = 4_int64

    type(mqc_gaussian_unformatted_matrix_file) :: temp_file
    type(mqc_molecule_data) :: moleculeInfo
    type(mqc_scf_integral) :: overlap
    type(mqc_gtoBasisSet) :: basis
    type(fast_basis_t) :: fbasis
    type(molecular_quadrature_grid) :: becke_grid

    logical :: use_becke = .true.
    logical :: auto_rmax = .false., explicit_rmax = .false.
    logical :: explicit_rmin = .false., explicit_rcut = .false., auto_rcut = .false.
    logical :: use_vdw_shift = .false., use_mapped_radial = .false.
    logical :: use_gauss_legendre_radial = .true.
    logical :: compute_validation = .false., unit_potential = .false.
    logical :: automation_data = .false., has_density = .false.

    integer(int64) :: profile_kind = PROFILE_QUADRATIC
    character(len=32) :: profile_name = 'quadratic'
    real(real64) :: cap_power = 2.0_real64
    real(real64) :: cap_max_val = 10.0_real64
    real(real64) :: cap_width = -1.0_real64
    real(real64) :: vdw_scale = 1.0_real64
    real(real64) :: radial_scale = 2.0_real64
    real(real64) :: density_tail_budget = 1.0e-5_real64

    integer(int64), allocatable :: atomic_numbers(:), cap_atoms(:)
    real(real64), allocatable :: atomic_radii(:), vdw_radii(:), angular_points(:,:)
    type(mqc_matrix) :: numerical_overlap, numerical_overlap_cap, analytical_matrix
    integer(int64) :: data_unit, profile_unit, n_electrons
    real(real64), allocatable :: density_array(:,:), analytical_array(:,:)
    real(real64) :: density_trace, pilot_tail
    type(mqc_scalar) :: numerical_trace, numerical_cap_trace, analytical_trace

    character(len=:), allocatable :: command, fileName, sphereLebedev, output_name, input_stem
    character(len=4096) :: matrix_path, auto_grid_path
    character(len=400) :: cutoff_text
    character(len=32) :: lebedev_source

    integer(int64) :: iOut = 6, nBasis, nAtoms, i, j, k, shell_index, angular_momentum
    real(real64) :: tail_radius, center_offset, alpha_min
    integer(int64) :: n_lebedev = 1454_int64, n_radial = 500_int64
    real(real64) :: r_min = 0.0_real64, r_max = 20.0_real64, r_cut = 3.0_real64, smoothing_length = 1.0_real64
    real(real64), allocatable :: leb_x(:), leb_y(:), leb_z(:), leb_w(:)
    real(real64), allocatable :: atom_coords_cache(:,:), radial_nodes(:), radial_weights(:)
    real(real64) :: radial_step

    ! Batched OpenMP + BLAS DSYRK integration buffers (deterministic reduction order).
    integer(int64), parameter :: block_size = 512_int64
    integer(int64) :: batch_blocks, n_total_blocks, batch_start, batch_count, blk_idx
    integer(int64) :: first, count_points, point, global_point, ir, ia, total_grid_pts
    integer(int64) :: n_active
    real(real64) :: centroid(3), xyz(3), radius, potential, rwa_point, t_start, t_grid, t_total_start
    real(real64), allocatable :: batch_pts(:,:,:), batch_meas(:,:)
    real(real64), allocatable :: s_batch(:,:,:), w_batch(:,:,:), prof_batch(:,:,:)
    integer(int64), allocatable :: batch_counts(:)
    logical, allocatable :: batch_has_w(:), batch_nonfinite(:)
    real(real64), allocatable :: values(:,:), weighted(:,:), active_weighted(:,:)
    real(real64), allocatable :: cap_measure(:), exps_buf(:), cart_buf(:), px_buf(:), py_buf(:), pz_buf(:)
    real(real64), allocatable :: s_sum(:,:), w_sum(:,:)
    integer(MQC_BlasInt) :: nb_blas, cnt_blas, act_blas
    logical :: auto_rmax_selected, auto_rcut_selected, cap_is_zero, grid_found

!==============================================================================
! PROGRAM START
!==============================================================================
    t_total_start = omp_get_wtime()

    write(iOut,'(*(A))') NEW_LINE('a'), ' ', repeat('*',73), NEW_LINE('a'), &
        '  Smooth Voronoi CAP integral generator', NEW_LINE('a'), &
        '  Becke-1988 atom-centered quadrature + fast GTO / BLAS DSYRK engine', NEW_LINE('a'), &
        ' ', repeat('*',73), NEW_LINE('a'), NEW_LINE('a'), &
        repeat(' ',26), 'Version 26.12-SmoothVoronoi', NEW_LINE('a'), NEW_LINE('a'), &
        'Thompson, Kinyua, & Simpson, Louisville KY, 2023-2026.', NEW_LINE('a'), &
        'Reference: Sommerfeld & Ehara, JCTC 11, 4627 (2015).', NEW_LINE('a')

    !---------------------------------------------------------------------------
    ! Parse command line arguments
    !---------------------------------------------------------------------------
    j = 1
    do i = 1, command_argument_count()
        if (i /= j) cycle
        call mqc_get_command_argument(i, command)

        select case(command)
        case('-h', '--help')
            call print_usage(iOut)
            stop
        case('-f')
            call require_next_arg(i, '-f')
            call mqc_get_command_argument(i+1, fileName)
            j = i + 2
        case('--output')
            call require_next_arg(i, '--output')
            call mqc_get_command_argument(i+1, output_name)
            k = len_trim(output_name)
            if (k > 4) then
                if (output_name(k-3:k) == '.mat') output_name = output_name(:k-4)
            end if
            if (len_trim(output_name) == 0) call mqc_error('Empty output filename', iOut)
            j = i + 2
        case('--lebedev_grid')
            call require_next_arg(i, '--lebedev_grid')
            call mqc_get_command_argument(i+1, sphereLebedev)
            j = i + 2
        case('--r_min')
            call require_next_arg(i, '--r_min')
            explicit_rmin = .true.
            call mqc_get_command_argument(i+1, command)
            read(command, *) r_min
            j = i + 2
        case('--auto_rmax')
            auto_rmax = .true.
            j = i + 1
        case('--r_max')
            call require_next_arg(i, '--r_max')
            explicit_rmax = .true.
            call mqc_get_command_argument(i+1, command)
            read(command, *) r_max
            j = i + 2
        case('--n_lebedev')
            call require_next_arg(i, '--n_lebedev')
            call mqc_get_command_argument(i+1, command)
            read(command, '(I20)') n_lebedev
            j = i + 2
        case('--n_radial')
            call require_next_arg(i, '--n_radial')
            call mqc_get_command_argument(i+1, command)
            read(command, '(I20)') n_radial
            j = i + 2
        case('--r_cut')
            call require_next_arg(i, '--r_cut')
            explicit_rcut = .true.
            call mqc_get_command_argument(i+1, command)
            read(command, *) r_cut
            j = i + 2
        case('--auto_rcut')
            auto_rcut = .true.
            j = i + 1
        case('--density_tail')
            call require_next_arg(i, '--density_tail')
            call mqc_get_command_argument(i+1, command)
            read(command, *) density_tail_budget
            j = i + 2
        case('--smoothing_length')
            call require_next_arg(i, '--smoothing_length')
            call mqc_get_command_argument(i+1, command)
            read(command, *) smoothing_length
            j = i + 2
        case('--vdw_shift')
            use_vdw_shift = .true.
            j = i + 1
        case('--vdw_scale')
            call require_next_arg(i, '--vdw_scale')
            call mqc_get_command_argument(i+1, command)
            read(command, *) vdw_scale
            use_vdw_shift = .true.
            j = i + 2
        case('--profile')
            call require_next_arg(i, '--profile')
            call mqc_get_command_argument(i+1, command)
            call set_profile_kind(trim(command), profile_kind, profile_name, cap_power)
            j = i + 2
        case('--power')
            call require_next_arg(i, '--power')
            call mqc_get_command_argument(i+1, command)
            read(command, *) cap_power
            profile_kind = PROFILE_POWER
            profile_name = 'power'
            j = i + 2
        case('--cap_max')
            call require_next_arg(i, '--cap_max')
            call mqc_get_command_argument(i+1, command)
            read(command, *) cap_max_val
            j = i + 2
        case('--cap_width')
            call require_next_arg(i, '--cap_width')
            call mqc_get_command_argument(i+1, command)
            read(command, *) cap_width
            j = i + 2
        case('--mapped_radial')
            use_mapped_radial = .true.
            j = i + 1
        case('--radial_scale')
            call require_next_arg(i, '--radial_scale')
            call mqc_get_command_argument(i+1, command)
            read(command, *) radial_scale
            use_mapped_radial = .true.
            j = i + 2
        case('--automation_data')
            automation_data = .true.
            j = i + 1
        case('--centroid_grid')
            use_becke = .false.
            j = i + 1
        case('--becke_grid')
            use_becke = .true.
            j = i + 1
        case('--unit_potential')
            unit_potential = .true.
            j = i + 1
        case('--equidistant_radial')
            use_gauss_legendre_radial = .false.
            j = i + 1
        case('--validate')
            compute_validation = .true.
            j = i + 1
        case default
            if (command(1:1) /= '-' .and. .not. allocated(fileName)) then
                fileName = command
                j = i + 1
            else
                call mqc_error_a('Unknown command-line argument', iOut, &
                    'argument', trim(command))
            end if
        end select
    end do

    !---------------------------------------------------------------------------
    ! Validate command-line parameters and determine automatic modes.
    !---------------------------------------------------------------------------
    if (auto_rmax .and. explicit_rmax) &
        call mqc_error('Choose --auto_rmax or --r_max, not both', iOut)
    if (auto_rcut .and. explicit_rcut) &
        call mqc_error('Choose --auto_rcut or --r_cut, not both', iOut)
    if (use_mapped_radial .and. .not. use_gauss_legendre_radial) &
        call mqc_error('Choose --mapped_radial or --equidistant_radial, not both', iOut)
    if (use_mapped_radial .and. (explicit_rmax .or. auto_rmax)) &
        call mqc_error('--mapped_radial maps (0, inf) and cannot be combined with --r_max/--auto_rmax', iOut)
    if (use_mapped_radial .and. explicit_rmin .and. r_min > 0.0_real64) &
        call mqc_error('--mapped_radial requires r_min = 0', iOut)

    if (.not. all(ieee_is_finite([r_min, r_max, r_cut, smoothing_length, cap_power, &
                                  cap_max_val, vdw_scale, radial_scale, density_tail_budget]))) &
        call mqc_error('All real parameters must be finite', iOut)
    if (cap_width > 0.0_real64 .and. .not. ieee_is_finite(cap_width)) &
        call mqc_error('cap_width must be finite', iOut)
    if (r_min < 0.0_real64) call mqc_error('r_min must be >= 0', iOut)
    if (.not. auto_rmax .and. .not. use_mapped_radial .and. explicit_rmax .and. r_max <= r_min) &
        call mqc_error('r_max must be > r_min', iOut)
    if (r_cut < 0.0_real64) call mqc_error('r_cut must be >= 0', iOut)
    if (smoothing_length <= 0.0_real64) call mqc_error('smoothing_length a must be > 0 bohr', iOut)
    if (cap_power < 1.0_real64) call mqc_error('CAP power exponent must be >= 1', iOut)
    if (cap_max_val <= 0.0_real64) call mqc_error('cap_max must be > 0', iOut)
    if (vdw_scale < 0.0_real64) call mqc_error('vdw_scale must be >= 0', iOut)
    if (radial_scale <= 0.0_real64) call mqc_error('radial_scale must be > 0', iOut)
    if (density_tail_budget <= 0.0_real64) call mqc_error('density_tail must be > 0', iOut)
    if (n_radial < 2_int64) call mqc_error('n_radial must be >= 2', iOut)
    if (n_lebedev < 1_int64) call mqc_error('n_lebedev must be >= 1', iOut)

    ! Automatic selection defaults when user does not specify r_max / r_cut by hand.
    auto_rmax_selected = (.not. use_mapped_radial) .and. (auto_rmax .or. (.not. explicit_rmax))
    auto_rcut_selected = (.not. unit_potential) .and. (auto_rcut .or. (.not. explicit_rcut))

    if (use_vdw_shift) then
        write(iOut,'(A,F6.3,A)') 'Using vdW-shifted Smooth Voronoi CAP (scale = ', vdw_scale, &
            ', profile = '//trim(profile_name)//')'
    else
        write(iOut,'(A)') 'Using Smooth Voronoi CAP (Sommerfeld & Ehara, JCTC 2015; profile = '// &
            trim(profile_name)//')'
    end if

    !---------------------------------------------------------------------------
    ! Resolve input Gaussian .mat file (direct .mat path or legacy 1-line list)
    !---------------------------------------------------------------------------
    if (.not. allocated(fileName)) call mqc_error('No input file provided', iOut)
    call resolve_matrix_path(fileName, matrix_path)

    !---------------------------------------------------------------------------
    ! Read Gaussian matrix file data and build fast shell evaluator
    !---------------------------------------------------------------------------
    call temp_file%getESTObj('overlap', est_integral=overlap, fileName=trim(matrix_path))
    analytical_matrix = overlap%getBlock('alpha')
    call temp_file%getMolData(moleculeInfo)
    call temp_file%loadGTOBasisSet(basis)
    nBasis = basis%nBasis
    nAtoms = MQC_Scalar_Get_Intrinsic_Integer(moleculeInfo%getNumAtoms())
    if (nAtoms < 1) call mqc_error('At least one atom is required', iOut)
    call mqc_print(nBasis, iOut, 'nBasis')
    call moleculeInfo%print(iOut)

    call build_fast_basis(basis, fbasis)

    ! Load density matrix if needed for --automation_data or automatic r_cut selection.
    if (automation_data .or. auto_rcut_selected) then
        call try_load_density(temp_file, analytical_matrix, nBasis, automation_data, &
            density_array, analytical_array, n_electrons, density_trace, has_density)
        if (automation_data) then
            write(iOut,'(A,ES24.16)') 'Automation density electron count = ', density_trace
            open(newunit=profile_unit, file='density_samples.bin', access='stream', &
                form='unformatted', status='replace')
        end if
    end if

    !---------------------------------------------------------------------------
    ! Load or generate Lebedev angular grid
    !---------------------------------------------------------------------------
    if (.not. is_supported_lebedev_size(n_lebedev)) &
        call mqc_error('Unsupported Lebedev point count', iOut)

    if (allocated(sphereLebedev)) then
        call load_lebedev_file(sphereLebedev, n_lebedev, leb_x, leb_y, leb_z, leb_w)
        lebedev_source = 'supplied file'
    else if (lebedevRuleIsSupported(n_lebedev)) then
        call setup_lebedev_angular_grid(n_lebedev, angular_points, leb_w)
        if (minval(leb_w) <= 0.0_real64) &
            call mqc_error('Common-grid CAP requires positive angular weights (rule has negative weights)', iOut)
        allocate(leb_x(n_lebedev), leb_y(n_lebedev), leb_z(n_lebedev))
        leb_x = angular_points(1,:)
        leb_y = angular_points(2,:)
        leb_z = angular_points(3,:)
        deallocate(angular_points)
        lebedev_source = 'MQCPack built-in'
    else
        call find_bundled_lebedev(n_lebedev, auto_grid_path, grid_found)
        if (.not. grid_found) &
            call mqc_error('Lebedev order > 2030 requires --lebedev_grid or bundled lebedev/ table', iOut)
        call load_lebedev_file(trim(auto_grid_path), n_lebedev, leb_x, leb_y, leb_z, leb_w)
        lebedev_source = 'bundled table'
    end if
    if (compute_validation) write(iOut,'(A,ES24.16)') 'Lebedev solid-angle weight sum = ', sum(leb_w)

    !---------------------------------------------------------------------------
    ! Cache non-ghost nuclear coordinates and atomic radii
    !---------------------------------------------------------------------------
    ! Ghost centers (Bq, Z = 0) only carry basis functions: they are not CAP atoms.
    allocate(atom_coords_cache(3, nAtoms), cap_atoms(nAtoms))
    j = 0
    do i = 1, nAtoms
        if (int(moleculeInfo%Atomic_Numbers%at(i)) == 0) cycle
        j = j + 1
        cap_atoms(j) = i
        atom_coords_cache(1, j) = moleculeInfo%Cartesian_Coordinates%at(1, i)
        atom_coords_cache(2, j) = moleculeInfo%Cartesian_Coordinates%at(2, i)
        atom_coords_cache(3, j) = moleculeInfo%Cartesian_Coordinates%at(3, i)
    end do
    if (j < 1) call mqc_error('At least one non-ghost atom is required', iOut)
    if (j < nAtoms) write(iOut,'(A,I0,A)') 'Ghost centers skipped for the CAP: ', nAtoms-j, ' (Z = 0)'
    nAtoms = j
    atom_coords_cache = atom_coords_cache(:, :nAtoms)

    allocate(atomic_numbers(nAtoms), vdw_radii(nAtoms))
    do i = 1, nAtoms
        atomic_numbers(i) = int(moleculeInfo%Atomic_Numbers%at(cap_atoms(i)))
        if (use_vdw_shift) then
            vdw_radii(i) = vdw_scale * vdw_radius_bohr(atomic_numbers(i))
        else
            vdw_radii(i) = 0.0_real64
        end if
    end do

    centroid = sum(atom_coords_cache, dim=2) / real(nAtoms, real64)

    !---------------------------------------------------------------------------
    ! Automatic r_max estimation from Gaussian basis tails
    !---------------------------------------------------------------------------
    if (auto_rmax_selected .or. (use_mapped_radial .and. auto_rcut_selected)) then
        ! Basis-tail heuristic: enclose every shell's estimated tail about every center.
        r_max = 0.0_real64
        do shell_index = 1, basis%nShells
            alpha_min = minval(basis%shells(shell_index)%alpha)
            if (.not. ieee_is_finite(alpha_min) .or. alpha_min <= 0.0_real64) &
                call mqc_error('Automatic extent requires finite positive exponents', iOut)
            angular_momentum = maxval(sum(basis%shells(shell_index)%lArrays, dim=1))
            tail_radius = sqrt((50.0_real64 + 2.0_real64*real(angular_momentum, real64)) / &
                               (2.0_real64*alpha_min))
            center_offset = 0.0_real64
            if (use_becke) then
                do i = 1, nAtoms
                    center_offset = max(center_offset, sqrt(sum((basis%shells(shell_index)%center - &
                        atom_coords_cache(:, i))**2)))
                end do
            else
                center_offset = sqrt(sum((basis%shells(shell_index)%center - centroid)**2))
            end if
            r_max = max(r_max, tail_radius + center_offset)
        end do
        if (.not. ieee_is_finite(r_max) .or. r_max <= r_min) &
            call mqc_error('Automatic extent is nonfinite or does not exceed r_min', iOut)
        if (auto_rmax_selected) then
            write(iOut,'(A,ES20.12)') 'Automatic initial r_max (bohr) = ', r_max
            write(iOut,'(A)') 'Heuristic only: converge radial/angular resolution and extent.'
        end if
    end if

    !---------------------------------------------------------------------------
    ! Automatic r_cut selection via fast pilot Becke density-tail integration
    !---------------------------------------------------------------------------
    if (auto_rcut_selected) then
        if (has_density) then
            call auto_select_rcut_from_density(fbasis, atom_coords_cache, atomic_numbers, &
                vdw_radii, smoothing_length, use_vdw_shift, use_mapped_radial, radial_scale, &
                r_min, r_max, density_array, n_electrons, density_tail_budget, r_cut, pilot_tail)
            write(iOut,'(A,F10.4,A,ES10.3,A,ES10.3,A)') &
                'Automatic r_cut (bohr) = ', r_cut, '  (pilot tail = ', pilot_tail, &
                ' e-, budget = ', density_tail_budget, ')'
        else
            if (use_vdw_shift) then
                r_cut = 2.0_real64
            else
                r_cut = 3.0_real64
            end if
            write(iOut,'(A,F8.3,A)') 'Automatic r_cut fallback (no real RHF/UHF density in .mat) = ', &
                r_cut, ' bohr'
        end if
    end if

    ! Default Manolopoulos absorber width if not explicitly given.
    if (profile_kind == PROFILE_MANOLOPOULOS .and. cap_width <= 0.0_real64) then
        if (use_mapped_radial) then
            cap_width = max(10.0_real64, r_max - r_cut)
        else
            cap_width = max(1.0_real64, r_max - r_cut)
        end if
    end if

    !---------------------------------------------------------------------------
    ! Report final parameters
    !---------------------------------------------------------------------------
    write(iOut,'(A)') 'Grid & CAP parameters (after defaults + validation):'
    write(iOut,'(A,F10.4,A)') '  r_min      (a0) = ', r_min, merge('  [manual]', '  [auto]  ', explicit_rmin)
    if (use_mapped_radial) then
        write(iOut,'(A,F10.4,A)') '  r_max      (a0) =   infinity  (mapped scale = ', radial_scale, ' a0)'
    else
        write(iOut,'(A,F10.4,A)') '  r_max      (a0) = ', r_max, merge('  [manual]', '  [auto]  ', explicit_rmax)
    end if
    write(iOut,'(A,F10.4,A)') '  r_cut      (a0) = ', r_cut, merge('  [manual]', '  [auto]  ', explicit_rcut)
    write(iOut,'(A,F10.4)')   '  smoothing a(a0) = ', smoothing_length
    write(iOut,'(A,I10)')     '  n_radial        = ', n_radial
    write(iOut,'(A,I10,A)')   '  n_lebedev       = ', n_lebedev, '  ('//trim(lebedev_source)//')'
    write(iOut,'(A,A)')       '  profile         = ', trim(profile_name)
    if (profile_kind == PROFILE_POWER) write(iOut,'(A,F10.4)') '  power exponent  = ', cap_power
    if (profile_kind == PROFILE_CAPPED) write(iOut,'(A,F10.4)') '  cap_max (Ha)    = ', cap_max_val
    if (profile_kind == PROFILE_MANOLOPOULOS) write(iOut,'(A,F10.4)') '  cap_width (a0)  = ', cap_width
    if (unit_potential) write(iOut,'(A)') '  TEST MODE: scalar potential W(r)=1'
    if (use_mapped_radial) then
        write(iOut,'(A)') '  radial rule     = semi-infinite mapped Gauss-Legendre (MQCPack)'
    else if (use_gauss_legendre_radial) then
        write(iOut,'(A)') '  radial rule     = Gauss-Legendre'
    else
        write(iOut,'(A)') '  radial rule     = equidistant composite Simpson'
    end if
    if (compute_validation) &
        write(iOut,'(A)') 'Validation mode: numerical-vs-analytical overlap + symmetry + PSD checks'

    !---------------------------------------------------------------------------
    ! Build radial and molecular Becke (or centroid) grid
    !---------------------------------------------------------------------------
    t_grid = omp_get_wtime()
    allocate(radial_nodes(n_radial), radial_weights(n_radial))
    if (use_mapped_radial) then
        call setup_quadrature_gauss_legendre_semi_infinite(n_radial, radial_scale, radial_nodes, radial_weights)
    else if (use_gauss_legendre_radial) then
        call setup_quadrature_gauss_legendre1d(n_radial, r_min, r_max, radial_nodes, radial_weights)
    else
        radial_step = (r_max - r_min) / real(n_radial - 1, real64)
        do i = 1, n_radial
            radial_nodes(i) = r_min + real(i - 1, real64) * radial_step
            radial_weights(i) = radial_quadrature_weight(i, n_radial, radial_step)
        end do
    end if

    if (n_radial > huge(total_grid_pts) / n_lebedev) call mqc_error('Grid count overflow', iOut)
    total_grid_pts = n_radial * n_lebedev
    if (use_becke) then
        allocate(angular_points(3, n_lebedev))
        call becke1988_radii_from_atomic_numbers(atomic_numbers, atomic_radii)
        angular_points(1,:) = leb_x
        angular_points(2,:) = leb_y
        angular_points(3,:) = leb_z
        call gridBeckeMolecular(becke_grid, atom_coords_cache, atomic_radii, &
            radial_nodes, radial_weights, angular_points, leb_w)
        deallocate(angular_points)
        total_grid_pts = becke_grid%pointCount()
        write(iOut,'(A,F8.4,A)') 'Grid: MQCPack atom-centered Becke-1988 partition (built in ', &
            omp_get_wtime() - t_grid, ' s)'
    else
        write(iOut,'(A)') 'Grid: molecular centroid'
    end if
    write(iOut,'(A,I0)') 'Grid points: ', total_grid_pts
    write(iOut,'(A,I0)') 'Maximum OpenMP threads: ', omp_get_max_threads()
    write(iOut,'(A)') 'Basis evaluation: fast zero-allocation GTO engine (MQCPack loadGTOBasisSet)'

    !---------------------------------------------------------------------------
    ! Batched OpenMP + BLAS DSYRK integration
    !   Fixed batch_blocks (independent of OMP_NUM_THREADS) guarantees exact
    !   bit-for-bit thread-count reproducibility while parallelizing BOTH AO
    !   evaluation AND BLAS DSYRK across threads with minimal fork-join overhead.
    !---------------------------------------------------------------------------
    n_total_blocks = (total_grid_pts + block_size - 1_int64) / block_size
    ! Cap batch matrix scratch to <= 64 MB, independent of thread count.
    batch_blocks = max(1_int64, min(16_int64, (4_int64 * 1024_int64 * 1024_int64) / max(1_int64, nBasis * nBasis)))

    allocate(s_sum(nBasis, nBasis), w_sum(nBasis, nBasis))
    allocate(s_batch(nBasis, nBasis, batch_blocks), w_batch(nBasis, nBasis, batch_blocks))
    allocate(batch_pts(3, block_size, batch_blocks), batch_meas(block_size, batch_blocks))
    allocate(batch_counts(batch_blocks), batch_has_w(batch_blocks), batch_nonfinite(batch_blocks))
    if (automation_data) allocate(prof_batch(2, block_size, batch_blocks))

    s_sum = 0.0_real64
    w_sum = 0.0_real64
    nb_blas = int(nBasis, kind=MQC_BlasInt)
    t_start = omp_get_wtime()

    do batch_start = 1_int64, n_total_blocks, batch_blocks
        batch_count = min(batch_blocks, n_total_blocks - batch_start + 1_int64)

        ! Stage coordinates and weights for this batch in deterministic grid order.
        do blk_idx = 1_int64, batch_count
            first = (batch_start + blk_idx - 2_int64) * block_size + 1_int64
            count_points = min(block_size, total_grid_pts - first + 1_int64)
            batch_counts(blk_idx) = count_points
            if (use_becke) then
                call becke_grid%copyBlock(first, batch_pts(:, 1:count_points, blk_idx), &
                    batch_meas(1:count_points, blk_idx))
                if (minval(batch_meas(1:count_points, blk_idx)) < 0.0_real64) &
                    call mqc_error('Negative Becke quadrature weight', iOut)
            end if
        end do

        batch_has_w(1:batch_count) = .false.
        batch_nonfinite(1:batch_count) = .false.

        !$omp parallel default(shared) &
        !$omp   private(blk_idx, first, count_points, point, global_point, ir, ia, xyz, radius, &
        !$omp           potential, rwa_point, n_active, cnt_blas, act_blas, values, weighted, &
        !$omp           active_weighted, cap_measure, exps_buf, cart_buf, px_buf, py_buf, pz_buf)
        allocate(values(nBasis, block_size), weighted(nBasis, block_size), &
                 active_weighted(nBasis, block_size), cap_measure(block_size))
        allocate(exps_buf(max(1_int64, fbasis%max_prim)), cart_buf(max(1_int64, fbasis%max_cart)))
        allocate(px_buf(0:fbasis%max_l), py_buf(0:fbasis%max_l), pz_buf(0:fbasis%max_l))

        !$omp do schedule(dynamic, 1)
        do blk_idx = 1_int64, batch_count
            first = (batch_start + blk_idx - 2_int64) * block_size + 1_int64
            count_points = batch_counts(blk_idx)
            n_active = 0_int64

            do point = 1_int64, count_points
                if (use_becke) then
                    xyz = batch_pts(:, point, blk_idx)
                else
                    global_point = first + point - 2_int64
                    ir = global_point / n_lebedev + 1_int64
                    ia = mod(global_point, n_lebedev) + 1_int64
                    radius = radial_nodes(ir)
                    xyz = centroid + radius * [leb_x(ia), leb_y(ia), leb_z(ia)]
                    batch_meas(point, blk_idx) = radial_weights(ir) * radius * radius * leb_w(ia)
                end if

                call eval_fast_basis_point(fbasis, xyz, values(:, point), &
                    exps_buf, cart_buf, px_buf, py_buf, pz_buf)

                if (unit_potential) then
                    if (automation_data) then
                        potential = eval_cap_potential(xyz, rwa_point)
                        prof_batch(1, point, blk_idx) = rwa_point
                    end if
                    potential = 1.0_real64
                else if (automation_data) then
                    potential = eval_cap_potential(xyz, rwa_point)
                    prof_batch(1, point, blk_idx) = rwa_point
                else
                    potential = eval_cap_potential(xyz)
                end if

                cap_measure(point) = batch_meas(point, blk_idx) * potential
                weighted(:, point) = values(:, point) * sqrt(batch_meas(point, blk_idx))
                if (cap_measure(point) > 0.0_real64) then
                    n_active = n_active + 1_int64
                    active_weighted(:, n_active) = values(:, point) * sqrt(cap_measure(point))
                end if
            end do

            if (.not. all(ieee_is_finite(values(:, 1:count_points))) .or. &
                .not. all(ieee_is_finite(cap_measure(1:count_points)))) then
                batch_nonfinite(blk_idx) = .true.
                cycle
            end if

            if (automation_data) then
                cnt_blas = int(count_points, kind=MQC_BlasInt)
                call dsymm('L', 'L', nb_blas, cnt_blas, 1.0_real64, density_array, nb_blas, &
                    values, nb_blas, 0.0_real64, weighted, nb_blas)
                prof_batch(2, 1:count_points, blk_idx) = &
                    sum(values(:, 1:count_points) * weighted(:, 1:count_points), dim=1)
                if (.not. all(ieee_is_finite(prof_batch(:, 1:count_points, blk_idx)))) then
                    batch_nonfinite(blk_idx) = .true.
                    cycle
                end if
                ! Restore weighted for overlap DSYRK.
                do point = 1_int64, count_points
                    weighted(:, point) = values(:, point) * sqrt(batch_meas(point, blk_idx))
                end do
            end if

            cnt_blas = int(count_points, kind=MQC_BlasInt)
            s_batch(:, :, blk_idx) = 0.0_real64
            call dsyrk('L', 'N', nb_blas, cnt_blas, 1.0_real64, weighted, nb_blas, &
                0.0_real64, s_batch(1, 1, blk_idx), nb_blas)

            if (n_active > 0_int64) then
                batch_has_w(blk_idx) = .true.
                act_blas = int(n_active, kind=MQC_BlasInt)
                w_batch(:, :, blk_idx) = 0.0_real64
                call dsyrk('L', 'N', nb_blas, act_blas, 1.0_real64, active_weighted, nb_blas, &
                    0.0_real64, w_batch(1, 1, blk_idx), nb_blas)
            end if
        end do
        !$omp end do

        deallocate(values, weighted, active_weighted, cap_measure, &
                   exps_buf, cart_buf, px_buf, py_buf, pz_buf)
        !$omp end parallel

        ! Deterministic block-order reduction into s_sum and w_sum (lower triangle).
        do blk_idx = 1_int64, batch_count
            if (batch_nonfinite(blk_idx)) call mqc_error('Nonfinite AO values, CAP weights, or density sample', iOut)
            count_points = batch_counts(blk_idx)
            if (automation_data) then
                if (minval(prof_batch(2, 1:count_points, blk_idx)) < -1.0e-10_real64) &
                    call mqc_error('Negative sampled density', iOut)
                prof_batch(2, 1:count_points, blk_idx) = &
                    max(0.0_real64, prof_batch(2, 1:count_points, blk_idx)) * batch_meas(1:count_points, blk_idx)
                write(profile_unit) prof_batch(:, 1:count_points, blk_idx)
            end if
            do j = 1, nBasis
                do i = j, nBasis
                    s_sum(i, j) = s_sum(i, j) + s_batch(i, j, blk_idx)
                end do
            end do
            if (batch_has_w(blk_idx)) then
                do j = 1, nBasis
                    do i = j, nBasis
                        w_sum(i, j) = w_sum(i, j) + w_batch(i, j, blk_idx)
                    end do
                end do
            end if
        end do
    end do

    ! Mirror exact lower triangle to upper triangle.
    do j = 1, nBasis
        do i = j + 1, nBasis
            s_sum(j, i) = s_sum(i, j)
            w_sum(j, i) = w_sum(i, j)
        end do
    end do

    deallocate(s_batch, w_batch, batch_pts, batch_meas, batch_counts, batch_has_w, batch_nonfinite)
    if (allocated(prof_batch)) deallocate(prof_batch)

    if (automation_data) then
        close(profile_unit)
        open(newunit=data_unit, file='cap_data.bin', access='stream', form='unformatted', status='replace')
        write(data_unit) nBasis, n_electrons
        write(data_unit) analytical_array, density_array, s_sum, w_sum
        close(data_unit)
    end if

    cap_is_zero = (maxval(abs(w_sum)) <= 1.0e-10_real64)
    numerical_overlap = s_sum
    numerical_overlap_cap = w_sum
    write(iOut,'(A,F12.4,A,F10.4,A)') 'CAP integration completed in ', &
        omp_get_wtime() - t_start, ' seconds (total wall: ', &
        omp_get_wtime() - t_total_start, ' s)'

!==============================================================================
! OUTPUT RESULTS
!==============================================================================

    call overlap%print(iOut, 'Analytical Overlap', Blank_At_Bottom=.true.)
    call numerical_overlap%print(iOut, 'Numerical Overlap')
    call numerical_overlap_cap%print(iOut, 'CAP matrix')

    numerical_trace = numerical_overlap%trace()
    numerical_cap_trace = numerical_overlap_cap%trace()
    analytical_trace = analytical_matrix%trace()

    write(iOut,'(A,F20.6)') 'Numerical Trace     = ', numerical_trace%rval()
    write(iOut,'(A,F20.6)') 'Numerical CAP Trace = ', numerical_cap_trace%rval()
    write(iOut,'(A,F20.6)') 'Analytical Trace    = ', analytical_trace%rval()

    if (compute_validation) call validate_results(overlap, numerical_overlap, &
                                                  numerical_overlap_cap, nBasis)

    if (.not. allocated(output_name)) then
        output_name = 'CAP_Mat'
        if (.not. automation_data) then
            input_stem = trim(matrix_path(scan(trim(matrix_path), '/', back=.true.) + 1:))
            i = scan(input_stem, '.', back=.true.)
            if (i > 1) input_stem = input_stem(:i-1)
            write(cutoff_text,'(F0.6)') r_cut
            cutoff_text = adjustl(cutoff_text)
            i = len_trim(cutoff_text)
            do while (i > 1)
                if (cutoff_text(i:i) /= '0') exit
                i = i - 1
            end do
            if (cutoff_text(i:i) == '.') i = i - 1
            if (i == 0) then
                output_name = 'CAP_'//input_stem//'_rcut_0'
            else if (cutoff_text(1:1) == '.') then
                output_name = 'CAP_'//input_stem//'_rcut_0'//cutoff_text(:i)
            else
                output_name = 'CAP_'//input_stem//'_rcut_'//cutoff_text(:i)
            end if
        end if
    end if
    call write_matrix_file(temp_file, output_name, overlap, numerical_overlap, &
        numerical_overlap_cap, cap_is_zero)

contains

!==============================================================================
! HELPER PROCEDURES
!==============================================================================

subroutine require_next_arg(arg_idx, flag_name)
    integer(int64), intent(in) :: arg_idx
    character(len=*), intent(in) :: flag_name
    if (arg_idx >= command_argument_count()) &
        call mqc_error_a('Missing value for command-line option', iOut, 'option', flag_name)
end subroutine require_next_arg

subroutine print_usage(unit_number)
    integer(int64), intent(in) :: unit_number
    write(unit_number,'(A)') 'Usage: noCAPs2withCAPs [MATRIX.mat | -f INPUT] [options]'
    write(unit_number,'(A)') 'Input:'
    write(unit_number,'(A)') '  MATRIX.mat               Gaussian .mat file directly (or pass via -f)'
    write(unit_number,'(A)') '  -f FILE                  Gaussian .mat file, or list file (1, then .mat path)'
    write(unit_number,'(A)') 'Automatic vs manual CAP bounds (bohr):'
    write(unit_number,'(A)') '  --r_min X                radial lower bound (auto: 0)'
    write(unit_number,'(A)') '  --r_max X                radial upper bound (auto: basis-tail estimate)'
    write(unit_number,'(A)') '  --auto_rmax              explicitly request automatic r_max'
    write(unit_number,'(A)') '  --r_cut X                CAP onset distance (auto: pilot density-tail quantile)'
    write(unit_number,'(A)') '  --auto_rcut              explicitly request automatic r_cut'
    write(unit_number,'(A)') '  --density_tail X         electron-tail budget for auto r_cut (default 1e-5)'
    write(unit_number,'(A)') 'Potential form:'
    write(unit_number,'(A)') '  --smoothing_length X     Voronoi smoothing a in bohr (default 1)'
    write(unit_number,'(A)') '  --vdw_shift              shift atomic distances by Bondi/Mantina/Alvarez vdW radii'
    write(unit_number,'(A)') '  --vdw_scale S            scale factor for vdW radii (implies --vdw_shift; default 1)'
    write(unit_number,'(A)') '  --profile NAME           quadratic (default), cubic, quartic, power, capped, manolopoulos'
    write(unit_number,'(A)') '  --power P                exponent for power profile (P >= 1)'
    write(unit_number,'(A)') '  --cap_max W              ceiling in hartree for capped/Krause-Schlegel profile (default 10)'
    write(unit_number,'(A)') '  --cap_width L            absorber width in bohr for manolopoulos profile'
    write(unit_number,'(A)') 'Quadrature:'
    write(unit_number,'(A)') '  --becke_grid             MQCPack atom-centered Becke-1988 grid (default)'
    write(unit_number,'(A)') '  --centroid_grid          common molecular-centroid spherical grid'
    write(unit_number,'(A)') '  --n_radial N             radial points (default 500)'
    write(unit_number,'(A)') '  --n_lebedev N            Lebedev points (default 1454; built-in <=2030 or lebedev/ table)'
    write(unit_number,'(A)') '  --lebedev_grid FILE      explicit angular grid file (optional)'
    write(unit_number,'(A)') '  --mapped_radial          MQCPack semi-infinite mapped Gauss-Legendre radial rule'
    write(unit_number,'(A)') '  --radial_scale R         mapping scale in bohr for --mapped_radial (default 2)'
    write(unit_number,'(A)') '  --equidistant_radial     composite Simpson radial rule instead of Gauss-Legendre'
    write(unit_number,'(A)') 'Diagnostics & output:'
    write(unit_number,'(A)') '  --output FILE            override generated matrix filename'
    write(unit_number,'(A)') '  --validate               overlap, symmetry, PSD, and factorization checks'
    write(unit_number,'(A)') '  --automation_data        export binary arrays and density samples for cap_auto.py'
    write(unit_number,'(A)') '  --unit_potential         test mode W(r)=1; CAP matrix must reproduce overlap'
    write(unit_number,'(A)') '  -h, --help               print this help'
    write(unit_number,'(A)') 'Output: CAP_<input-stem>_rcut_<cutoff>.mat (real, unscaled W; no eta).'
end subroutine print_usage

subroutine set_profile_kind(name_in, kind_out, label_out, power_out)
    character(len=*), intent(in) :: name_in
    integer(int64), intent(out) :: kind_out
    character(len=32), intent(out) :: label_out
    real(real64), intent(inout) :: power_out
    character(len=32) :: lower

    lower = adjustl(name_in)
    call string_change_case(lower, 'l')
    select case(trim(lower))
    case('quadratic', 'quad')
        kind_out = PROFILE_QUADRATIC
        label_out = 'quadratic'
        power_out = 2.0_real64
    case('cubic')
        kind_out = PROFILE_POWER
        label_out = 'cubic'
        power_out = 3.0_real64
    case('quartic')
        kind_out = PROFILE_POWER
        label_out = 'quartic'
        power_out = 4.0_real64
    case('power')
        kind_out = PROFILE_POWER
        label_out = 'power'
    case('capped', 'krause_schlegel', 'ks')
        kind_out = PROFILE_CAPPED
        label_out = 'capped'
    case('manolopoulos', 'tfcap')
        kind_out = PROFILE_MANOLOPOULOS
        label_out = 'manolopoulos'
    case default
        call mqc_error_a('Unknown --profile option', iOut, 'profile', trim(name_in))
    end select
end subroutine set_profile_kind

subroutine resolve_matrix_path(input_arg, mat_path)
    character(len=*), intent(in) :: input_arg
    character(len=4096), intent(out) :: mat_path
    integer(int64) :: klen, unit_no, ios, n_files
    character(len=4) :: suffix
    logical :: exists

    inquire(file=trim(input_arg), exist=exists)
    if (.not. exists) call mqc_error_a('Error opening file', iOut, 'fileName', trim(input_arg))

    klen = len_trim(input_arg)
    if (klen > 4) then
        suffix = input_arg(klen-3:klen)
        call string_change_case(suffix, 'l')
        if (suffix == '.mat' .or. suffix == '.faf') then
            mat_path = trim(input_arg)
            return
        end if
    end if

    open(newunit=unit_no, file=trim(input_arg), status='old', iostat=ios)
    if (ios /= 0) call mqc_error_a('Error opening file', iOut, 'fileName', trim(input_arg))
    read(unit=unit_no, fmt='(i20)', iostat=ios) n_files
    if (ios /= 0) then
        close(unit_no)
        call mqc_error('Error reading file number', iOut)
    end if
    if (n_files /= 1_int64) then
        close(unit_no)
        call mqc_error('Input list must contain exactly one matrix file', iOut)
    end if
    read(unit=unit_no, fmt='(A)', iostat=ios) mat_path
    close(unit_no)
    if (ios /= 0 .or. len_trim(mat_path) == 0) call mqc_error('Missing matrix file path', iOut)
end subroutine resolve_matrix_path

subroutine find_bundled_lebedev(n_pts, path_out, found_out)
    integer(int64), intent(in) :: n_pts
    character(len=4096), intent(out) :: path_out
    logical, intent(out) :: found_out
    character(len=4096) :: exe_path, exe_dir
    character(len=32) :: n_str
    integer(int64) :: slash_pos

    write(n_str, '(I0)') n_pts
    found_out = .false.
    path_out = ''

    ! Try next to executable first, then current working directory.
    call get_command_argument(0, exe_path)
    slash_pos = scan(trim(exe_path), '/', back=.true.)
    if (slash_pos > 0) then
        exe_dir = exe_path(1:slash_pos)
        path_out = trim(exe_dir)//'lebedev/lebedev_'//trim(n_str)//'.txt'
        inquire(file=trim(path_out), exist=found_out)
        if (found_out) return
    end if

    path_out = 'lebedev/lebedev_'//trim(n_str)//'.txt'
    inquire(file=trim(path_out), exist=found_out)
end subroutine find_bundled_lebedev

subroutine load_lebedev_file(path, n_pts, lx, ly, lz, lw)
    character(len=*), intent(in) :: path
    integer(int64), intent(in) :: n_pts
    real(real64), allocatable, intent(out) :: lx(:), ly(:), lz(:), lw(:)
    real(real64), allocatable :: tx(:), ty(:), tz(:), tw(:)
    real(real64) :: th_deg, ph_deg, th_rad, ph_rad, dummy_w
    integer(int64) :: unit_no, ios, idx

    open(newunit=unit_no, file=trim(path), status='old', iostat=ios)
    if (ios /= 0) call mqc_error('Error opening Lebedev file', iOut)

    allocate(tx(n_pts), ty(n_pts), tz(n_pts), tw(n_pts))
    do idx = 1, n_pts
        read(unit=unit_no, fmt=*, iostat=ios) th_deg, ph_deg, tw(idx)
        if (ios /= 0) then
            close(unit_no)
            write(iOut,*) 'Error reading Lebedev data at line ', idx
            error stop 1
        end if
        th_rad = th_deg * (pi / 180.0_real64)
        ph_rad = ph_deg * (pi / 180.0_real64)
        tx(idx) = cos(th_rad) * sin(ph_rad)
        ty(idx) = sin(th_rad) * sin(ph_rad)
        tz(idx) = cos(ph_rad)
    end do
    read(unit=unit_no, fmt=*, iostat=ios) th_deg, ph_deg, dummy_w
    close(unit_no)
    if (ios == 0) call mqc_error('Lebedev file has more points than --n_lebedev', iOut)
    if (ios > 0) call mqc_error('Malformed trailing Lebedev data', iOut)

    if (.not. all(ieee_is_finite(tx)) .or. .not. all(ieee_is_finite(ty)) .or. .not. all(ieee_is_finite(tz))) &
        call mqc_error('Non-finite Lebedev coordinate', iOut)
    if (.not. all(ieee_is_finite(tw))) call mqc_error('Non-finite Lebedev weight', iOut)
    if (minval(tw) <= 0.0_real64) call mqc_error('Common-grid CAP requires positive weights', iOut)
    if (abs(sum(tw) - 1.0_real64) > 1.0e-10_real64) &
        call mqc_error('Lebedev weights must sum to one in supplied-file convention', iOut)

    allocate(lx(n_pts), ly(n_pts), lz(n_pts), lw(n_pts))
    lx = tx; ly = ty; lz = tz
    lw = tw * 4.0_real64 * pi
end subroutine load_lebedev_file

subroutine build_fast_basis(mqc_basis, fb)
    type(mqc_gtoBasisSet), intent(in) :: mqc_basis
    type(fast_basis_t), intent(out) :: fb
    integer(int64) :: s, p, ic, ao_cursor, n_p, n_c, n_b, l_val
    real(real64) :: a_min
    real(real64), allocatable :: c2b(:,:)

    fb%n_shells = mqc_basis%nShells
    fb%n_basis = mqc_basis%nBasis
    fb%max_prim = 0_int64
    fb%max_cart = 0_int64
    fb%max_l = 0_int64
    allocate(fb%shells(fb%n_shells))

    ao_cursor = 1_int64
    do s = 1, fb%n_shells
        n_p = size(mqc_basis%shells(s)%alpha)
        n_c = mqc_basis%shells(s)%shell2nCartesian()
        n_b = mqc_basis%shells(s)%shell2nBasis()
        l_val = maxval(sum(mqc_basis%shells(s)%lArrays, dim=1))

        fb%shells(s)%n_prim = n_p
        fb%shells(s)%n_cart = n_c
        fb%shells(s)%n_basis = n_b
        fb%shells(s)%l_ang = l_val
        fb%shells(s)%ao_start = ao_cursor
        fb%shells(s)%ao_end = ao_cursor + n_b - 1_int64
        fb%shells(s)%center = mqc_basis%shells(s)%center
        fb%shells(s)%is_pure = (mqc_basis%shells(s)%getAngularRepresentation() == MQC_CGTF_REAL_PURE) &
                               .and. (l_val > 1_int64)

        allocate(fb%shells(s)%alpha(n_p))
        allocate(fb%shells(s)%eff_coeff(n_p, n_c))
        allocate(fb%shells(s)%l_arrays(3, n_c))
        fb%shells(s)%alpha = mqc_basis%shells(s)%alpha
        fb%shells(s)%l_arrays = mqc_basis%shells(s)%lArrays
        do ic = 1, n_c
            do p = 1, n_p
                fb%shells(s)%eff_coeff(p, ic) = mqc_basis%shells(s)%primitiveNorm(p, ic) * &
                                                mqc_basis%shells(s)%coefficient(p)
            end do
        end do

        a_min = minval(fb%shells(s)%alpha)
        if (a_min > 0.0_real64) then
            ! Safe screening: exp(-(60 + 2*l)) < 1e-26 even before polynomial decay.
            fb%shells(s)%r2_cutoff = (60.0_real64 + 2.0_real64 * real(l_val, real64)) / a_min
        else
            fb%shells(s)%r2_cutoff = huge(1.0_real64)
        end if

        if (fb%shells(s)%is_pure) then
            c2b = mqc_basis%shells(s)%getCartesianToBasis()
            allocate(fb%shells(s)%c2b_t(n_b, n_c))
            fb%shells(s)%c2b_t = transpose(c2b)
            deallocate(c2b)
        end if

        fb%max_prim = max(fb%max_prim, n_p)
        fb%max_cart = max(fb%max_cart, n_c)
        fb%max_l = max(fb%max_l, l_val)
        ao_cursor = ao_cursor + n_b
    end do
    if (ao_cursor - 1_int64 /= fb%n_basis) &
        call mqc_error('Fast basis AO count mismatch with MQCPack basis', iOut)
end subroutine build_fast_basis

pure subroutine eval_fast_basis_point(fb, r_xyz, out_vals, exps, cart, px, py, pz)
    type(fast_basis_t), intent(in) :: fb
    real(real64), intent(in) :: r_xyz(3)
    real(real64), intent(out) :: out_vals(:)
    real(real64), intent(inout) :: exps(:), cart(:), px(0:), py(0:), pz(0:)
    integer(int64) :: s, p, ic, ib, l_ang, n_p, n_c, n_b, a0, a1
    real(real64) :: dx, dy, dz, r2, rad_sum, ang_val, acc

    do s = 1, fb%n_shells
        a0 = fb%shells(s)%ao_start
        a1 = fb%shells(s)%ao_end
        dx = r_xyz(1) - fb%shells(s)%center(1)
        dy = r_xyz(2) - fb%shells(s)%center(2)
        dz = r_xyz(3) - fb%shells(s)%center(3)
        r2 = dx*dx + dy*dy + dz*dz

        if (r2 > fb%shells(s)%r2_cutoff) then
            out_vals(a0:a1) = 0.0_real64
            cycle
        end if

        n_p = fb%shells(s)%n_prim
        l_ang = fb%shells(s)%l_ang

        do p = 1, n_p
            exps(p) = exp(-fb%shells(s)%alpha(p) * r2)
        end do

        if (l_ang == 0_int64) then
            rad_sum = 0.0_real64
            do p = 1, n_p
                rad_sum = rad_sum + fb%shells(s)%eff_coeff(p, 1) * exps(p)
            end do
            out_vals(a0) = rad_sum
        else if (l_ang == 1_int64) then
            rad_sum = 0.0_real64
            do p = 1, n_p
                rad_sum = rad_sum + fb%shells(s)%eff_coeff(p, 1) * exps(p)
            end do
            out_vals(a0) = rad_sum * dx
            rad_sum = 0.0_real64
            do p = 1, n_p
                rad_sum = rad_sum + fb%shells(s)%eff_coeff(p, 2) * exps(p)
            end do
            out_vals(a0 + 1) = rad_sum * dy
            rad_sum = 0.0_real64
            do p = 1, n_p
                rad_sum = rad_sum + fb%shells(s)%eff_coeff(p, 3) * exps(p)
            end do
            out_vals(a0 + 2) = rad_sum * dz
        else
            px(0) = 1.0_real64; py(0) = 1.0_real64; pz(0) = 1.0_real64
            do p = 1, l_ang
                px(p) = px(p - 1) * dx
                py(p) = py(p - 1) * dy
                pz(p) = pz(p - 1) * dz
            end do

            n_c = fb%shells(s)%n_cart
            do ic = 1, n_c
                rad_sum = 0.0_real64
                do p = 1, n_p
                    rad_sum = rad_sum + fb%shells(s)%eff_coeff(p, ic) * exps(p)
                end do
                ang_val = px(fb%shells(s)%l_arrays(1, ic)) * &
                          py(fb%shells(s)%l_arrays(2, ic)) * &
                          pz(fb%shells(s)%l_arrays(3, ic))
                cart(ic) = rad_sum * ang_val
            end do

            if (fb%shells(s)%is_pure) then
                n_b = fb%shells(s)%n_basis
                do ib = 1, n_b
                    acc = 0.0_real64
                    do ic = 1, n_c
                        acc = acc + fb%shells(s)%c2b_t(ib, ic) * cart(ic)
                    end do
                    out_vals(a0 + ib - 1_int64) = acc
                end do
            else
                out_vals(a0:a1) = cart(1:n_c)
            end if
        end if
    end do
end subroutine eval_fast_basis_point

subroutine try_load_density(faf, s_mat, nb, strict_required, p_arr, s_arr, n_elec, tr_out, ok_out)
    type(mqc_gaussian_unformatted_matrix_file), intent(inout) :: faf
    type(mqc_matrix), intent(in) :: s_mat
    integer(int64), intent(in) :: nb
    logical, intent(in) :: strict_required
    real(real64), allocatable, intent(out) :: p_arr(:,:), s_arr(:,:)
    integer(int64), intent(out) :: n_elec
    real(real64), intent(out) :: tr_out
    logical, intent(out) :: ok_out

    type(mqc_matrix) :: p_mat, p_beta
    logical :: found_alpha, found_beta
    integer(int64) :: ii, jj

    ok_out = .false.
    tr_out = 0.0_real64
    n_elec = 0_int64

    if (faf%isGeneral()) then
        if (strict_required) call mqc_error('Automation currently requires real RHF/ROHF/UHF density', iOut)
        return
    end if

    call faf%getArray('ALPHA DENSITY MATRIX', p_mat, foundOut=found_alpha)
    if (.not. found_alpha) then
        if (strict_required) call mqc_error('ALPHA DENSITY MATRIX not found for automation', iOut)
        return
    end if
    if (MQC_Matrix_HaveComplex(p_mat)) then
        if (strict_required) call mqc_error('Automation requires a real density', iOut)
        return
    end if

    if (faf%isUnrestricted()) then
        call faf%getArray('BETA DENSITY MATRIX', p_beta, foundOut=found_beta)
        if (.not. found_beta) then
            if (strict_required) call mqc_error('BETA DENSITY MATRIX not found for unrestricted automation', iOut)
            return
        end if
        if (MQC_Matrix_HaveComplex(p_beta)) then
            if (strict_required) call mqc_error('Automation requires a real beta density', iOut)
            return
        end if
        p_mat = p_mat + p_beta
    end if

    allocate(p_arr(nb, nb), s_arr(nb, nb))
    do jj = 1, nb
        do ii = 1, nb
            p_arr(ii, jj) = p_mat%at(ii, jj)
            s_arr(ii, jj) = s_mat%at(ii, jj)
        end do
    end do

    n_elec = faf%getVal('nElectrons')
    tr_out = sum(p_arr * transpose(s_arr))
    ! Gaussian restricted files may expose a one-spin or spin-summed record.
    if (faf%isRestricted() .and. abs(2.0_real64 * tr_out - real(n_elec, real64)) < 1.0e-7_real64) &
        p_arr = 2.0_real64 * p_arr
    tr_out = sum(p_arr * transpose(s_arr))

    if (abs(tr_out - real(n_elec, real64)) > 1.0e-6_real64 .or. .not. all(ieee_is_finite(p_arr))) then
        if (strict_required) call mqc_error('Density convention/electron count mismatch', iOut)
        deallocate(p_arr, s_arr)
        return
    end if
    ok_out = .true.
end subroutine try_load_density

subroutine auto_select_rcut_from_density(fb, atoms_xyz, z_nums, radii_vdw, a_smooth, &
    shifted, mapped_rad, rad_scale, rmin_in, rmax_in, p_mat, n_elec, tail_budget, rcut_out, tail_out)
    type(fast_basis_t), intent(in) :: fb
    real(real64), intent(in) :: atoms_xyz(:,:), radii_vdw(:), a_smooth, rad_scale, rmin_in, rmax_in
    integer(int64), intent(in) :: z_nums(:), n_elec
    logical, intent(in) :: shifted, mapped_rad
    real(real64), intent(in) :: p_mat(:,:), tail_budget
    real(real64), intent(out) :: rcut_out, tail_out

    integer(int64), parameter :: n_rad_pilot = 150_int64, n_leb_pilot = 302_int64
    integer(int64), parameter :: pblk = 256_int64
    real(real64), parameter :: bin_dr = 0.05_real64, round_step = 0.25_real64
    type(molecular_quadrature_grid) :: pgrid
    real(real64), allocatable :: prad_r(:), prad_w(:), pang_pts(:,:), pang_w(:), bradii(:)
    real(real64), allocatable :: bpts(:,:), bmeas(:), vals(:,:), pvals(:,:), hist(:), hist_local(:)
    real(real64), allocatable :: exps_b(:), cart_b(:), px_b(:), py_b(:), pz_b(:)
    integer(int64) :: n_pts, n_bins, n_blks, b, p_first, p_cnt, pt, ibin, nb_loc
    integer(MQC_BlasInt) :: nb_b, cnt_b
    real(real64) :: r_coord, rho_pt, mass_pt, cum_tail, r_quant, r_hist_max, total_elec

    nb_loc = fb%n_basis
    nb_b = int(nb_loc, kind=MQC_BlasInt)

    allocate(prad_r(n_rad_pilot), prad_w(n_rad_pilot))
    if (mapped_rad) then
        call setup_quadrature_gauss_legendre_semi_infinite(n_rad_pilot, rad_scale, prad_r, prad_w)
    else
        call setup_quadrature_gauss_legendre1d(n_rad_pilot, rmin_in, rmax_in, prad_r, prad_w)
    end if
    call setup_lebedev_angular_grid(n_leb_pilot, pang_pts, pang_w)
    call becke1988_radii_from_atomic_numbers(z_nums, bradii)
    call gridBeckeMolecular(pgrid, atoms_xyz, bradii, prad_r, prad_w, pang_pts, pang_w)
    n_pts = pgrid%pointCount()

    r_hist_max = max(rmax_in, 40.0_real64)
    n_bins = int(ceiling(r_hist_max / bin_dr), kind=int64) + 2_int64
    allocate(hist(n_bins))
    hist = 0.0_real64

    n_blks = (n_pts + pblk - 1_int64) / pblk

    !$omp parallel default(shared) &
    !$omp   private(b, p_first, p_cnt, pt, ibin, r_coord, rho_pt, mass_pt, cnt_b, &
    !$omp           bpts, bmeas, vals, pvals, hist_local, exps_b, cart_b, px_b, py_b, pz_b)
    allocate(bpts(3, pblk), bmeas(pblk), vals(nb_loc, pblk), pvals(nb_loc, pblk), hist_local(n_bins))
    allocate(exps_b(max(1_int64, fb%max_prim)), cart_b(max(1_int64, fb%max_cart)))
    allocate(px_b(0:fb%max_l), py_b(0:fb%max_l), pz_b(0:fb%max_l))
    hist_local = 0.0_real64

    !$omp do schedule(dynamic, 4)
    do b = 1_int64, n_blks
        p_first = (b - 1_int64) * pblk + 1_int64
        p_cnt = min(pblk, n_pts - p_first + 1_int64)
        call pgrid%copyBlock(p_first, bpts(:, 1:p_cnt), bmeas(1:p_cnt))
        do pt = 1_int64, p_cnt
            call eval_fast_basis_point(fb, bpts(:, pt), vals(:, pt), exps_b, cart_b, px_b, py_b, pz_b)
        end do
        cnt_b = int(p_cnt, kind=MQC_BlasInt)
        call dsymm('L', 'L', nb_b, cnt_b, 1.0_real64, p_mat, nb_b, vals, nb_b, 0.0_real64, pvals, nb_b)
        do pt = 1_int64, p_cnt
            rho_pt = max(0.0_real64, dot_product(vals(:, pt), pvals(:, pt)))
            mass_pt = rho_pt * bmeas(pt)
            if (mass_pt <= 0.0_real64) cycle
            r_coord = smooth_voronoi_coord(bpts(:, pt), atoms_xyz, radii_vdw, a_smooth, shifted)
            ibin = min(n_bins, max(1_int64, int(floor(r_coord / bin_dr), kind=int64) + 1_int64))
            hist_local(ibin) = hist_local(ibin) + mass_pt
        end do
    end do
    !$omp end do

    !$omp critical(pilot_hist_reduce)
    hist = hist + hist_local
    !$omp end critical(pilot_hist_reduce)
    deallocate(bpts, bmeas, vals, pvals, hist_local, exps_b, cart_b, px_b, py_b, pz_b)
    !$omp end parallel

    total_elec = sum(hist)
    if (abs(total_elec - real(n_elec, real64)) > max(0.05_real64, 1.0e-2_real64 * real(n_elec, real64))) then
        write(iOut,'(A,F10.4,A,I0)') 'WARNING: pilot density count = ', total_elec, &
            ' vs expected nElectrons = ', n_elec
    end if

    ! Walk inward from outer bins to find quantile where tail <= tail_budget.
    cum_tail = 0.0_real64
    r_quant = 0.0_real64
    do ibin = n_bins, 1_int64, -1_int64
        if (cum_tail + hist(ibin) > tail_budget) then
            r_quant = real(ibin, real64) * bin_dr
            exit
        end if
        cum_tail = cum_tail + hist(ibin)
    end do

    ! Round upward to round_step and add one safety step (matches cap_auto.py).
    rcut_out = (ceiling(r_quant / round_step) + 1_int64) * round_step
    if (.not. mapped_rad .and. rcut_out >= rmax_in) then
        rcut_out = max(0.0_real64, 0.5_real64 * rmax_in)
    end if

    ! Report exact pilot tail above selected rcut_out.
    tail_out = 0.0_real64
    do ibin = 1_int64, n_bins
        if (real(ibin - 1_int64, real64) * bin_dr >= rcut_out) tail_out = tail_out + hist(ibin)
    end do
end subroutine auto_select_rcut_from_density

pure function is_supported_lebedev_size(n_points) result(supported)
    integer(int64), intent(in) :: n_points
    logical :: supported
    integer(int64), parameter :: sizes(32) = [ &
        6_int64, 14_int64, 26_int64, 38_int64, 50_int64, 74_int64, 86_int64, 110_int64, &
        146_int64, 170_int64, 194_int64, 230_int64, 266_int64, 302_int64, 350_int64, &
        434_int64, 590_int64, 770_int64, 974_int64, 1202_int64, 1454_int64, 1730_int64, &
        2030_int64, 2354_int64, 2702_int64, 3074_int64, 3470_int64, 3890_int64, &
        4334_int64, 4802_int64, 5294_int64, 5810_int64 ]
    supported = any(sizes == n_points)
end function is_supported_lebedev_size

! Bondi (1964) / Mantina et al. (2009) / Alvarez (2013) atomic vdW radii in bohr.
pure function vdw_radius_bohr(z) result(r_bohr)
    integer(int64), intent(in) :: z
    real(real64) :: r_bohr
    ! Radii in Angstrom for Z = 1..118 (Alvarez, Dalton Trans. 2013, 42, 8617; Bondi/Mantina for light elements).
    real(real64), parameter :: r_ang(118) = [ &
        1.20_real64, 1.40_real64, & ! H, He
        1.82_real64, 1.53_real64, 1.92_real64, 1.70_real64, 1.55_real64, 1.52_real64, 1.47_real64, 1.54_real64, & ! Li-Ne
        2.27_real64, 1.73_real64, 1.84_real64, 2.10_real64, 1.80_real64, 1.80_real64, 1.75_real64, 1.88_real64, & ! Na-Ar
        2.75_real64, 2.31_real64, 2.58_real64, 2.46_real64, 2.42_real64, 2.45_real64, 2.45_real64, 2.44_real64, & ! K-Fe
        2.40_real64, 2.40_real64, 2.38_real64, 2.39_real64, 1.87_real64, 2.11_real64, 1.85_real64, 1.90_real64, & ! Co-Se
        1.85_real64, 2.02_real64, & ! Br, Kr
        3.03_real64, 2.49_real64, 2.71_real64, 2.52_real64, 2.56_real64, 2.45_real64, 2.44_real64, 2.46_real64, & ! Rb-Ru
        2.44_real64, 2.15_real64, 2.53_real64, 2.49_real64, 1.93_real64, 2.17_real64, 2.06_real64, 2.06_real64, & ! Rh-Te
        1.98_real64, 2.16_real64, & ! I, Xe
        3.43_real64, 2.68_real64, 2.98_real64, 2.88_real64, 2.92_real64, 2.95_real64, 2.90_real64, 2.90_real64, & ! Cs-Sm
        2.87_real64, 2.83_real64, 2.79_real64, 2.87_real64, 2.81_real64, 2.83_real64, 2.79_real64, 2.80_real64, & ! Eu-Yb
        2.74_real64, 2.63_real64, 2.53_real64, 2.57_real64, 2.49_real64, 2.48_real64, 2.41_real64, 2.29_real64, & ! Lu-Pt
        2.32_real64, 2.45_real64, 1.96_real64, 2.02_real64, 2.07_real64, 1.97_real64, 2.02_real64, 2.20_real64, & ! Au-Rn
        3.48_real64, 2.83_real64, 2.80_real64, 2.93_real64, 2.88_real64, 2.71_real64, 2.82_real64, 2.81_real64, & ! Fr-Pu
        2.83_real64, 3.05_real64, 3.40_real64, 3.05_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, & ! Am-No
        2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, & ! Lr-Ds
        2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64, 2.70_real64 ]  ! Rg-Og

    if (z >= 1_int64 .and. z <= 118_int64) then
        r_bohr = r_ang(z) / angPBohr
    else
        r_bohr = 2.0_real64 / angPBohr
    end if
end function vdw_radius_bohr

pure function radial_quadrature_weight(index, n_points, step) result(weight)
    integer(int64), intent(in) :: index, n_points
    real(real64), intent(in) :: step
    real(real64) :: weight
    integer(int64) :: tail_start

    weight = 0.0_real64
    if (n_points == 2_int64) then
        weight = 0.5_real64 * step
    else if (mod(n_points, 2_int64) == 1_int64) then
        if (index == 1_int64 .or. index == n_points) then
            weight = step / 3.0_real64
        else if (mod(index, 2_int64) == 0_int64) then
            weight = 4.0_real64 * step / 3.0_real64
        else
            weight = 2.0_real64 * step / 3.0_real64
        end if
    else if (n_points == 4_int64) then
        if (index == 1_int64 .or. index == 4_int64) then
            weight = 3.0_real64 * step / 8.0_real64
        else
            weight = 9.0_real64 * step / 8.0_real64
        end if
    else
        ! Simpson 1/3 through point n-3, plus Simpson 3/8 on the last three intervals.
        tail_start = n_points - 3_int64
        if (index <= tail_start) then
            if (index == 1_int64 .or. index == tail_start) then
                weight = weight + step / 3.0_real64
            else if (mod(index, 2_int64) == 0_int64) then
                weight = weight + 4.0_real64 * step / 3.0_real64
            else
                weight = weight + 2.0_real64 * step / 3.0_real64
            end if
        end if
        if (index >= tail_start) then
            if (index == tail_start .or. index == n_points) then
                weight = weight + 3.0_real64 * step / 8.0_real64
            else
                weight = weight + 9.0_real64 * step / 8.0_real64
            end if
        end if
    end if
end function radial_quadrature_weight

pure function smooth_voronoi_coord(point_xyz, atoms_xyz, radii_vdw, a_smooth, shifted) result(rwa)
    real(real64), intent(in) :: point_xyz(3), atoms_xyz(:,:), radii_vdw(:), a_smooth
    logical, intent(in) :: shifted
    real(real64) :: rwa
    integer(int64) :: atom, n_at
    real(real64) :: d2(size(atoms_xyz, 2)), scaled(size(atoms_xyz, 2)), delta(size(atoms_xyz, 2))
    real(real64) :: nearest, u

    n_at = size(atoms_xyz, 2)
    if (shifted) then
        do atom = 1, n_at
            u = max(0.0_real64, sqrt(sum((point_xyz - atoms_xyz(:, atom))**2)) - radii_vdw(atom))
            d2(atom) = u * u
        end do
    else
        do atom = 1, n_at
            d2(atom) = sum((point_xyz - atoms_xyz(:, atom))**2)
        end do
    end if
    nearest = minval(d2)
    delta = d2 - nearest
    ! Divide differences by a twice, avoiding overflow/underflow of a**2.
    scaled = (1.0_real64 / (1.0_real64 + (delta / a_smooth) / a_smooth))**2
    rwa = sqrt(dot_product(scaled, d2) / sum(scaled))
end function smooth_voronoi_coord

! Smooth Voronoi (or vdW-shifted) CAP potential with selectable radial profile.
function eval_cap_potential(point_xyz, rwa_out) result(w)
    real(real64), intent(in) :: point_xyz(3)
    real(real64), optional, intent(out) :: rwa_out
    real(real64) :: w, rwa, s, x, frac
    real(real64), parameter :: c_man = 2.6220575542921198_real64
    real(real64), parameter :: a_man = 1.0_real64 - 16.0_real64 / (c_man**3)
    real(real64), parameter :: b_man = (1.0_real64 - 17.0_real64 / (c_man**3)) / (c_man**2)
    real(real64), parameter :: frac_max = 0.95_real64

    rwa = smooth_voronoi_coord(point_xyz, atom_coords_cache, vdw_radii, smoothing_length, use_vdw_shift)
    if (present(rwa_out)) rwa_out = rwa

    s = rwa - r_cut
    if (s <= 0.0_real64) then
        w = 0.0_real64
        return
    end if

    select case(profile_kind)
    case(PROFILE_QUADRATIC)
        w = s * s
    case(PROFILE_POWER)
        w = s ** cap_power
    case(PROFILE_CAPPED)
        w = min(cap_max_val, s * s)
    case(PROFILE_MANOLOPOULOS)
        frac = min(frac_max, s / cap_width)
        x = c_man * frac
        w = max(0.0_real64, a_man*x - b_man*(x**3) + 4.0_real64/((c_man - x)**2) - 4.0_real64/((c_man + x)**2))
    case default
        w = s * s
    end select
end function eval_cap_potential

subroutine validate_results(analytical, numerical, cap_mat, nb)
    type(mqc_scf_integral), intent(in) :: analytical
    type(mqc_matrix), intent(in) :: numerical, cap_mat
    integer(int64), intent(in) :: nb
    real(real64) :: diff, max_diff_ovlp, max_asym_ovlp, max_asym_cap, val
    real(real64) :: num_ij, num_ji, ana_ij, cap_ij, cap_ji
    integer(int64) :: ii, jj, kk, n_negative
    type(mqc_matrix) :: analytical_mat, cap_eigenvectors
    type(mqc_vector) :: cap_eigenvalues
    real(real64), allocatable :: reconstructed(:,:)
    real(real64) :: min_eval, max_eval, most_negative, scale, diff_norm, ref_norm
    real(real64), parameter :: eta_diagnostic = 0.01_real64

    write(iOut,'(/,A)') repeat('=', 60)
    write(iOut,'(A)')   'Validation checks'
    write(iOut,'(A)')   repeat('=', 60)

    analytical_mat = analytical%getBlock('alpha')

    max_diff_ovlp = 0.0_real64
    max_asym_ovlp = 0.0_real64
    max_asym_cap  = 0.0_real64
    do jj = 1, nb
        do ii = 1, nb
            num_ij = numerical%at(ii, jj)
            ana_ij = analytical_mat%at(ii, jj)
            diff = abs(num_ij - ana_ij)
            if (diff > max_diff_ovlp) max_diff_ovlp = diff
            if (ii < jj) then
                num_ji = numerical%at(jj, ii)
                diff = abs(num_ij - num_ji)
                if (diff > max_asym_ovlp) max_asym_ovlp = diff
                cap_ij = cap_mat%at(ii, jj)
                cap_ji = cap_mat%at(jj, ii)
                diff = abs(cap_ij - cap_ji)
                if (diff > max_asym_cap) max_asym_cap = diff
            end if
        end do
    end do

    write(iOut,'(A,ES12.4)') '  max |S_num - S_analytical|     = ', max_diff_ovlp
    write(iOut,'(A,ES12.4)') '  max |S_ij - S_ji| (numerical)  = ', max_asym_ovlp
    write(iOut,'(A,ES12.4)') '  max |CAP_ij - CAP_ji|          = ', max_asym_cap

    call cap_mat%diag(EVals=cap_eigenvalues, EVecs=cap_eigenvectors)
    min_eval = huge(1.0_real64)
    max_eval = -huge(1.0_real64)
    most_negative = 0.0_real64
    n_negative = 0_int64
    do kk = 1, nb
        val = cap_eigenvalues%at(kk)
        min_eval = min(min_eval, val)
        max_eval = max(max_eval, val)
        if (val < 0.0_real64) then
            n_negative = n_negative + 1_int64
            most_negative = min(most_negative, val)
        end if
    end do
    write(iOut,'(A,ES12.4)') '  CAP minimum eigenvalue         = ', min_eval
    write(iOut,'(A,ES12.4)') '  CAP maximum eigenvalue         = ', max_eval
    write(iOut,'(A,I0,A,ES12.4)') '  CAP negative eigenvalues       = ', n_negative, &
        '; most negative = ', most_negative

    allocate(reconstructed(nb, nb))
    reconstructed = 0.0_real64
    do jj = 1, nb
        do ii = 1, nb
            do kk = 1, nb
                scale = cap_eigenvalues%at(kk)
                scale = max(0.0_real64, scale)
                reconstructed(ii, jj) = reconstructed(ii, jj) + 2.0_real64 * eta_diagnostic * scale * &
                    cap_eigenvectors%at(ii, kk) * cap_eigenvectors%at(jj, kk)
            end do
        end do
    end do
    diff_norm = 0.0_real64
    ref_norm = 0.0_real64
    do jj = 1, nb
        do ii = 1, nb
            diff_norm = diff_norm + (reconstructed(ii, jj) - &
                2.0_real64 * eta_diagnostic * cap_mat%at(ii, jj))**2
            ref_norm = ref_norm + (2.0_real64 * eta_diagnostic * cap_mat%at(ii, jj))**2
        end do
    end do
    if (ref_norm > 0.0_real64) then
        write(iOut,'(A,ES12.4)') '  ||B^T B-2 eta W||/||2 eta W|| = ', sqrt(diff_norm / ref_norm)
    else
        write(iOut,'(A)') '  factorization closure          = zero CAP matrix'
    end if
    deallocate(reconstructed)

    if (max_diff_ovlp > 1.0e-5_real64) &
        write(iOut,'(A)') '  WARNING: numerical overlap deviates from analytical by > 1e-5 -- increase n_radial/n_lebedev?'
    if (max_asym_ovlp > 1.0e-10_real64 .or. max_asym_cap > 1.0e-10_real64) &
        write(iOut,'(A)') '  WARNING: symmetric-copy logic may be broken (off-diagonal asymmetry > 1e-10)'
    if (min_eval < -1.0e-10_real64 * max(1.0_real64, abs(max_eval))) &
        call mqc_error('CAP has a significant negative eigenvalue', iOut)
    write(iOut,'(A)') ''
end subroutine validate_results

subroutine write_matrix_file(file_handle, file_name, analytical, numerical, cap, zero_cap)
    type(mqc_gaussian_unformatted_matrix_file), intent(inout) :: file_handle
    character(len=*), intent(in) :: file_name
    type(mqc_scf_integral), intent(in) :: analytical
    type(mqc_matrix), intent(in) :: numerical, cap
    logical, intent(in) :: zero_cap

    if (file_handle%isOpen()) call Close_MatF(file_handle%UnitNumber)

    call file_handle%create(trim(file_name)//'.mat')
    call file_handle%writeESTObj('analytical overlap', est_integral=analytical)
    call file_handle%writeArray('numerical overlap', numerical)
    if (zero_cap) then
        call file_handle%writeArray('Complex Absorbing Potential', cap, storage='full')
        call file_handle%writeArray('Alpha Complex Absorbing Potential', cap, storage='full')
        call file_handle%writeArray('Beta Complex Absorbing Potential', cap, storage='full')
    else
        call file_handle%writeArray('Complex Absorbing Potential', cap)
        call file_handle%writeArray('Alpha Complex Absorbing Potential', cap)
        call file_handle%writeArray('Beta Complex Absorbing Potential', cap)
    end if
    call Close_MatF(file_handle%UnitNumber)

    write(iOut,'(A)') ''
    write(iOut,'(A)') 'Written matrix file: '//trim(file_name)//'.mat'
end subroutine write_matrix_file

end program noCaps_to_withCaps
