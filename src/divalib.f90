!*************************************************************************
!>
!  Object oriented interface to DIVA, the variable order Adams method
!  ODE solver from MATH77.
!
!  Solves systems of ordinary differential equations of first or second
!  order (orders can be mixed), `y_i^(d_i) = f_i(t, y)`, with the
!  equations integrated directly in their given order.
!
!### Usage
!
!```fortran
!  use divalib
!  type(diva_solver) :: s
!  call s%initialize(neq=2, order=2, derivs=two_body)
!  call s%set_tolerance(1.0e-10_wp)
!  call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp])  ! [x, x', y, y']
!  call s%integrate(10.0_wp, y, istat)                     ! y at t = 10
!```
!
!  or, to handle the output points and events one at a time:
!
!```fortran
!  call s%start(0.0_wp, y0, tf=10.0_wp, output_interval=1.0_wp)
!  do
!     call s%advance(event)
!     select case (event)
!     case (DIVA_INITIAL, DIVA_OUTPUT, DIVA_FINAL); print *, s%t(), s%y()
!     case (DIVA_FINISHED); exit
!     case (DIVA_ERROR); error stop s%message()
!     end select
!  end do
!```
!
!  The state vector `y` holds, for each equation in turn, its `d_i`
!  values `y_i, y_i', ..., y_i^(d_i-1)`.  The derivative routine returns
!  `f(i) = y_i^(d_i)`.
!
!  This is a layer over the engine in [[diva_core]], which it drives by
!  reverse communication; see the DIVA documentation for the details of
!  the methods and options.

    module divalib

    use diva_constants, only: wp, kdim
    use diva_core, only: diva_class

    implicit none

    private

    public :: wp

    ! events returned by advance (the output kinds are DIVA's KORD(1) values)
    integer, parameter, public :: DIVA_INITIAL = 1      !! output at the initial point
    integer, parameter, public :: DIVA_OUTPUT = 2       !! output at `t0 + k*output_interval`
    integer, parameter, public :: DIVA_FINAL = 3        !! output at the final point `tf`
    integer, parameter, public :: DIVA_N_STEPS = 4      !! output every `every_n_steps` steps
    integer, parameter, public :: DIVA_POINT = 5        !! output at one of `output_points` (see [[diva_solver:point_index]])
    integer, parameter, public :: DIVA_STEP = 6         !! output at the end of every step (`every_step`)
    integer, parameter, public :: DIVA_STEP_CHANGE = 8  !! the step size was changed (`report_step_changes`)
    integer, parameter, public :: DIVA_EVENT = 10       !! a zero of an event function was found (see [[diva_solver:event_index]])
    integer, parameter, public :: DIVA_FINISHED = 11    !! the integration reached `tf`
    integer, parameter, public :: DIVA_WARNING = 12     !! a warning (see [[diva_solver:message]]); [[diva_solver:advance]] continues
    integer, parameter, public :: DIVA_ERROR = -1       !! an error; see [[diva_solver:message]]

    ! kinds of error control for add_tolerance_group
    integer, parameter, public :: DIVA_ABSOLUTE = 1       !! absolute error tolerance
    integer, parameter, public :: DIVA_RELATIVE = 2       !! relative to the size of the derivatives (updated by DIVA)
    integer, parameter, public :: DIVA_RELATIVE_FIXED = 3 !! tolerance times a factor that the user sets
    integer, parameter, public :: DIVA_NO_CHECK = 4       !! no error control

    ! how the final point is reached (start: final=)
    integer, parameter, public :: DIVA_INTERPOLATE = 0  !! integrate past it and interpolate (default)
    integer, parameter, public :: DIVA_INTEGRATE = 1    !! integrate exactly to it
    integer, parameter, public :: DIVA_EXTRAPOLATE = -1 !! extrapolate from the last step

    type, public :: diva_stats
        !! Statistics of an integration (see [[diva_solver:stats]]).
        integer :: steps = 0             !! number of steps taken
        integer :: evaluations = 0       !! number of calls of the derivative routine
        real(wp) :: h = 0.0_wp           !! the current step size
        integer, allocatable :: orders(:) !! the current integration order of each equation
        integer :: max_differences = 0   !! number of differences kept for each equation
                                         !! (the integration orders are less than this)
        real(wp) :: error_ratio = 0.0_wp !! largest (estimated error) / (requested error)
                                         !! for an equation on the last step
        integer :: worst_equation = 0    !! the equation with that ratio
    end type diva_stats

    type, public :: diva_solver
        !! The DIVA solver.  Extend this type to give the user routines
        !! access to problem data.
        private
        type(diva_class) :: core  !! the DIVA engine

        procedure(diva_derivs), pointer, nopass :: derivs => null() !! the derivatives
        procedure(diva_events), pointer, nopass :: g => null()      !! the event functions

        integer :: neq = 0                !! number of equations
        integer :: ny = 0                 !! size of the state vector
        integer, allocatable :: order(:)  !! order of each equation
        logical :: initialized = .false.  !! initialize was called
        logical :: started = .false.      !! start was called, and the integration can go on
        logical :: resume = .false.       !! call the engine before looking at KORD

        ! settings
        integer, allocatable :: tol_codes(:)    !! KORD values for option 16
        real(wp), allocatable :: tol_values(:)  !! F values for option 16
        real(wp) :: step(5) = 0.0_wp            !! h0, hinc, hdec, hmin, hmax
        logical :: step_control = .false.       !! option 12 is used
        logical :: fixed_step = .false.         !! the user controls the step size (option 12 < 0)
        real(wp) :: new_h = 0.0_wp              !! new step size for the next step (fixed step), or 0
        logical :: report_steps = .false.       !! step size changes are reported as events
        integer :: n_interp = 0, n_extrap = 0   !! number of event functions of each kind
        real(wp) :: event_tol = 0.0_wp          !! tolerance for locating the events
        integer, allocatable :: eq_groups(:)    !! option 18
        integer, allocatable :: order_groups(:) !! option 19

        ! output requests
        logical :: every_step = .false.     !! output at the end of every step
        logical :: print_messages = .true.  !! print DIVA's error messages and warnings

        ! status
        integer :: istat = 0                     !! 0, or `DIVA_ERROR` after an error
        character(len=:), allocatable :: msg     !! the last error message or warning
        integer :: event_k = 0      !! index of the last event function with a zero
        integer :: point_k = 0      !! index in output_points of the last DIVA_POINT
        integer :: nfe = 0          !! derivative evaluations
        integer :: grp = 0          !! option 18 group being evaluated

        ! the DIVA arrays
        real(wp), allocatable :: tspecs(:)  !! DIVA's TSPECS: t, h, output interval, final point, output points
        real(wp), allocatable :: yv(:)      !! DIVA's Y: the solution, then its base values
        real(wp), allocatable :: f(:)       !! DIVA's F: derivatives, option data, difference tables
        integer, allocatable :: kord(:)     !! DIVA's KORD: flags, integration orders, option data
        integer, allocatable :: iopt(:)     !! DIVA's IOPT: the options
        integer :: k16 = 0, k17 = 0, k18 = 0, k19 = 0  !! where the data of options 16 to 19 start in KORD (0: not used)
        integer :: m12 = 0, m16 = 0, m21 = 0           !! where the data of options 12, 16 and 21 start in F (0: not used)
        real(wp), allocatable :: gv(:), gt6(:), gt7(:)  !! event function values

    contains
        private
        procedure, public :: initialize
        procedure, public :: set_tolerance
        procedure, public :: add_tolerance_group
        procedure, public :: set_step
        procedure, public :: set_events
        procedure, public :: set_equation_groups
        procedure, public :: set_order_groups
        procedure, public :: start
        procedure, public :: advance
        procedure, public :: integrate
        procedure, public :: restart
        procedure, public :: discontinuity
        procedure, public :: interpolate
        procedure, public :: t => solver_t
        procedure, public :: y => solver_y
        procedure, public :: h => solver_h
        procedure, public :: step_count
        procedure, public :: stats
        procedure, public :: change_step
        procedure, public :: derivative_evaluations
        procedure, public :: event_index
        procedure, public :: point_index
        procedure, public :: group => solver_group
        procedure, public :: status => solver_status
        procedure, public :: message => solver_message
        procedure, public :: dump
        procedure, public :: set_messages
        procedure :: set_error
        procedure :: call_derivs
        procedure :: eval_g
    end type diva_solver

    abstract interface
        subroutine diva_derivs(me, t, y, f)
            !! The derivatives: `f(i)` is the highest derivative of equation `i`.
            import :: wp, diva_solver
            implicit none
            class(diva_solver), intent(inout) :: me
            real(wp), intent(in) :: t     !! the independent variable
            real(wp), intent(in) :: y(:)  !! the state: for each equation, its value and derivatives up to order d_i-1
            real(wp), intent(out) :: f(:)
        end subroutine diva_derivs
        subroutine diva_events(me, t, y, g)
            !! The event functions: the zeros of `g(i)` are located.  The first
            !! `n_interpolating` are checked after each step (by interpolation),
            !! the next `n_extrapolating` before each derivative evaluation (so
            !! the integration does not step past their zeros, e.g. where the
            !! derivatives are discontinuous).
            import :: wp, diva_solver
            implicit none
            class(diva_solver), intent(inout) :: me
            real(wp), intent(in) :: t     !! the independent variable
            real(wp), intent(in) :: y(:)  !! the state
            real(wp), intent(out) :: g(:) !! the values of the event functions (interpolating ones first)
        end subroutine diva_events
    end interface
    public :: diva_derivs, diva_events

    contains
!*************************************************************************

    subroutine initialize(me, neq, order, derivs, orders, status)
        !! Set up the problem.  This also resets all the settings.
        class(diva_solver), intent(inout) :: me
        integer, intent(in) :: neq                  !! number of equations
        integer, intent(in), optional :: order      !! order of all the equations (1 or 2, default 1)
        procedure(diva_derivs) :: derivs            !! the derivatives
        integer, intent(in), optional :: orders(:)  !! order of each equation (instead of `order`)
        integer, intent(out), optional :: status    !! 0 if no error
        integer :: ord(max(neq, 1))
        me%istat = 0
        me%msg = ''
        me%initialized = .false.
        me%started = .false.
        ord = 1
        if (present(order)) ord = order
        if (present(orders)) then
            if (size(orders) /= neq) then
                call me%set_error('initialize: size(orders) must equal neq')
            else
                ord = orders
            end if
        end if
        if (neq < 1) call me%set_error('initialize: neq must be >= 1')
        if (any(ord < 1) .or. any(ord > 2)) call me%set_error('initialize: equation orders must be 1 or 2')
        if (present(status)) status = me%istat
        if (me%istat /= 0) return
        me%neq = neq
        me%order = ord(1:neq)
        me%ny = sum(me%order)
        me%derivs => derivs
        me%g => null()
        me%tol_codes = [integer ::]
        me%tol_values = [real(wp) ::]
        me%step = 0.0_wp
        me%step_control = .false.
        me%fixed_step = .false.
        me%new_h = 0.0_wp
        me%n_interp = 0
        me%n_extrap = 0
        me%event_tol = 0.0_wp
        me%eq_groups = [integer ::]
        me%order_groups = [integer ::]
        me%nfe = 0
        me%initialized = .true.
    end subroutine initialize

    subroutine set_tolerance(me, tol)
        !! The same absolute error tolerance for all the equations
        !! (for an equation of order 2 it applies to its first derivative).
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: tol  !! the absolute error tolerance
        me%tol_codes = [integer ::]
        me%tol_values = [real(wp) ::]
        call me%add_tolerance_group(me%neq, tol)
    end subroutine set_tolerance

    subroutine add_tolerance_group(me, last, tol, kind, factor, code)
        !! Error control for the next group of equations, which ends with
        !! equation `last` (groups are added in order).
        class(diva_solver), intent(inout) :: me
        integer, intent(in) :: last            !! last equation in the group
        real(wp), intent(in) :: tol            !! the tolerance (base tolerance for the relative kinds)
        integer, intent(in), optional :: kind  !! `DIVA_ABSOLUTE` (default), `DIVA_RELATIVE`,
                                               !! `DIVA_RELATIVE_FIXED` or `DIVA_NO_CHECK`
        real(wp), intent(in), optional :: factor !! relative error factor: the tolerance used is
                                               !! `tol*factor`.  For `DIVA_RELATIVE` this is the
                                               !! initial value (default 1), which DIVA updates.
        integer, intent(in), optional :: code  !! for `DIVA_RELATIVE`: 2 to 5, DIVA's `-L_k` (default 3)
        integer :: k, c
        real(wp) :: fac
        k = DIVA_ABSOLUTE
        if (present(kind)) k = kind
        fac = 1.0_wp
        if (present(factor)) fac = factor
        c = 3
        if (present(code)) c = code
        select case (k)
        case (DIVA_ABSOLUTE)
            me%tol_codes = [me%tol_codes, last]
            me%tol_values = [me%tol_values, tol]
        case (DIVA_RELATIVE)
            if (c < 2 .or. c > 5) then
                call me%set_error('add_tolerance_group: code must be 2 to 5')
                return
            end if
            me%tol_codes = [me%tol_codes, -c, last]
            me%tol_values = [me%tol_values, tol, fac]
        case (DIVA_RELATIVE_FIXED)
            me%tol_codes = [me%tol_codes, -1, last]
            me%tol_values = [me%tol_values, tol, fac]
        case (DIVA_NO_CHECK)
            me%tol_codes = [me%tol_codes, 0, last]
            me%tol_values = [me%tol_values, -1.0_wp, -1.0_wp]
        case default
            call me%set_error('add_tolerance_group: unknown kind')
        end select
    end subroutine add_tolerance_group

    subroutine set_step(me, h0, hinc, hdec, hmin, hmax, fixed)
        !! Step size settings (0 or absent: DIVA's default).
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in), optional :: h0    !! initial step size (not critical), or the
                                                !! step size with `fixed`
        real(wp), intent(in), optional :: hinc  !! factor for increasing the step size (1.125 to 4, default 2)
        real(wp), intent(in), optional :: hdec  !! factor for decreasing it (0.25 to 0.875, default 0.5)
        real(wp), intent(in), optional :: hmin  !! smallest step size allowed
        real(wp), intent(in), optional :: hmax  !! largest step size allowed
        logical, intent(in), optional :: fixed  !! use the step size `h0` for every step, with no
                                                !! error control (DIVA's option 12 < 0).  It can
                                                !! be changed with [[diva_solver:change_step]].
                                                !! `hinc`, `hdec`, `hmin` and `hmax` are not used.
        if (present(fixed)) me%fixed_step = fixed
        if (present(h0)) me%step(1) = h0
        if (present(hinc)) me%step(2) = hinc
        if (present(hdec)) me%step(3) = hdec
        if (present(hmin)) me%step(4) = hmin
        if (present(hmax)) me%step(5) = hmax
        me%step_control = any(me%step(2:5) /= 0.0_wp)
    end subroutine set_step

    subroutine set_events(me, g, n_interpolating, n_extrapolating, tol)
        !! Event functions (DIVA's G-stops): the integration stops at their zeros.
        class(diva_solver), intent(inout) :: me
        procedure(diva_events) :: g                     !! the event functions
        integer, intent(in), optional :: n_interpolating !! number checked after each step
        integer, intent(in), optional :: n_extrapolating !! number checked before each derivative evaluation
        real(wp), intent(in), optional :: tol            !! tolerance for locating the zeros (0: as accurately
                                                        !! as possible; < 0: until |g| <= |tol|)
        me%g => g
        me%n_interp = 0
        me%n_extrap = 0
        if (present(n_interpolating)) me%n_interp = n_interpolating
        if (present(n_extrapolating)) me%n_extrap = n_extrapolating
        if (present(tol)) me%event_tol = tol
        if (me%n_interp < 0 .or. me%n_extrap < 0 .or. me%n_interp > 500 .or. me%n_extrap > 500) &
            call me%set_error('set_events: the number of event functions must be 0 to 500')
    end subroutine set_events

    subroutine set_equation_groups(me, last)
        !! Groups of equations for the derivative evaluation (DIVA's option 18,
        !! e.g. for variational equations): the predicted derivatives of a
        !! group are computed after the previous group has been corrected.
        !! `last(i)` is the last equation of group i+1 (group 1 ends at
        !! `last(1)`); the last entry must be `neq`.  See [[diva_solver:group]].
        class(diva_solver), intent(inout) :: me
        integer, intent(in) :: last(:)  !! the last equation of each group (the last entry is `neq`)
        me%eq_groups = last
    end subroutine set_equation_groups

    subroutine set_order_groups(me, codes)
        !! Control of the integration orders for groups of equations (DIVA's
        !! option 19): `codes` are the values `L_k` described in the DIVA
        !! documentation.
        class(diva_solver), intent(inout) :: me
        integer, intent(in) :: codes(:)  !! DIVA's option 19 values `L_k`
        me%order_groups = codes
    end subroutine set_order_groups

    subroutine start(me, t0, y0, tf, output_interval, output_points, every_step, &
                     every_n_steps, report_step_changes, skip_initial, final, &
                     status)
        !! Start an integration.
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t0     !! initial value of the independent variable
        real(wp), intent(in) :: y0(:)  !! initial state
        real(wp), intent(in), optional :: tf  !! final point (default: none; see [[diva_solver:integrate]])
        real(wp), intent(in), optional :: output_interval !! output every `output_interval`
        real(wp), intent(in), optional :: output_points(:) !! extra output points
        logical, intent(in), optional :: every_step        !! output at the end of every step
        integer, intent(in), optional :: every_n_steps     !! output every n steps
        logical, intent(in), optional :: report_step_changes !! output when the step size changes
        logical, intent(in), optional :: skip_initial      !! no output at the initial point
        integer, intent(in), optional :: final             !! how `tf` is reached: `DIVA_INTERPOLATE`
                                                           !! (default), `DIVA_INTEGRATE` or `DIVA_EXTRAPOLATE`
        integer, intent(out), optional :: status           !! 0 if no error

        real(wp) :: dir, h0, big
        integer :: npts, nf, nk, nt, i, k
        integer :: iopt(40), ni
        type(diva_class) :: fresh_core  ! a new engine: DIVA keeps the options of
                                        ! the previous integration otherwise

        me%istat = 0
        me%msg = ''
        me%started = .false.
        if (.not. me%initialized) call me%set_error('start: initialize has not been called')
        if (me%istat == 0) then
            if (size(y0) /= me%ny) call me%set_error('start: size(y0) must be the sum of the equation orders')
            if (me%fixed_step) then
                if (me%step(1) == 0.0_wp) call me%set_error('start: a fixed step needs the step size h0')
                ! DIVA requires error control to be set, but does not use it
                if (size(me%tol_codes) == 0) call me%set_tolerance(1.0_wp)
            end if
            if (size(me%tol_codes) == 0) call me%set_error('start: no error tolerance was set')
        end if
        if (me%istat /= 0) then
            if (present(status)) status = me%istat
            return
        end if

        big = 0.1_wp * huge(1.0_wp)
        dir = 1.0_wp
        if (present(tf)) then
            if (tf < t0) dir = -1.0_wp
        end if
        if (me%step(1) /= 0.0_wp) dir = sign(1.0_wp, me%step(1))
        h0 = me%step(1)
        if (h0 == 0.0_wp) then
            h0 = 1.0e-3_wp * dir
            if (present(tf)) then
                if (tf /= t0) h0 = 1.0e-3_wp * (tf - t0)
            end if
        end if
        npts = 0
        if (present(output_points)) npts = size(output_points)
        me%every_step = .false.
        if (present(every_step)) me%every_step = every_step

        ! ---- the DIVA arrays
        nt = 4 + npts
        nk = 3 + me%neq + size(me%tol_codes) + me%neq + size(me%eq_groups) + size(me%order_groups) + 5
        nf = me%neq + size(me%tol_values) + 4 + 1 + kdim*me%neq + 10
        if (allocated(me%tspecs)) deallocate (me%tspecs)
        if (allocated(me%yv)) deallocate (me%yv)
        if (allocated(me%f)) deallocate (me%f)
        if (allocated(me%kord)) deallocate (me%kord)
        allocate (me%tspecs(nt), source=0.0_wp)
        allocate (me%yv(2*me%ny), source=0.0_wp)
        allocate (me%f(nf), source=0.0_wp)
        allocate (me%kord(nk), source=0)

        me%tspecs(1) = t0
        me%tspecs(2) = h0
        me%tspecs(3) = dir * big
        if (present(output_interval)) me%tspecs(3) = sign(output_interval, dir)
        me%tspecs(4) = t0 + dir * big
        if (present(tf)) me%tspecs(4) = tf
        if (npts > 0) me%tspecs(5:) = output_points
        me%yv(1:me%ny) = y0

        ! KORD: 1:3 flags, 4:neq+3 integration orders, then the options
        k = me%neq + 4
        me%k16 = k
        me%kord(k:k+size(me%tol_codes)-1) = me%tol_codes
        k = k + size(me%tol_codes)
        me%k17 = 0
        if (any(me%order /= me%order(1))) then
            me%k17 = k
            me%kord(k:k+me%neq-1) = me%order
            k = k + me%neq
        end if
        me%k18 = 0
        if (size(me%eq_groups) > 0) then
            me%k18 = k
            me%kord(k:k+size(me%eq_groups)-1) = me%eq_groups
            k = k + size(me%eq_groups)
        end if
        me%k19 = 0
        if (size(me%order_groups) > 0) then
            me%k19 = k
            me%kord(k:k+size(me%order_groups)-1) = me%order_groups
            k = k + size(me%order_groups)
        end if

        ! F: 1:neq derivatives, then the tolerances and options
        k = me%neq + 1
        me%m16 = k
        me%f(k:k+size(me%tol_values)-1) = me%tol_values
        k = k + size(me%tol_values)
        me%m12 = 0
        if (me%step_control .and. .not. me%fixed_step) then
            me%m12 = k
            me%f(k:k+3) = me%step(2:5)
            k = k + 4
        end if
        me%m21 = 0
        if (me%n_interp + me%n_extrap > 0 .and. me%event_tol /= 0.0_wp) then
            me%m21 = k
            me%f(k) = me%event_tol
            k = k + 1
        end if

        ! the options
        ni = 0
        call add([16, me%k16, me%m16])
        if (me%k17 > 0) then
            call add([17, -me%k17])
        else if (me%order(1) /= 1) then
            call add([17, me%order(1)])
        end if
        call add([13, 14])                   ! reverse communication
        if (present(skip_initial)) then
            if (skip_initial) call add([1])
        end if
        if (present(final)) then
            if (final /= DIVA_INTERPOLATE) call add([3, final])
        end if
        if (present(every_n_steps)) then
            if (every_n_steps > 0) call add([4, every_n_steps])
        end if
        if (npts > 0) call add([5, 4 + npts])
        if (me%n_interp > 0) then
            call add([6, me%n_interp])
        else if (me%every_step) then
            call add([6, -1])
        end if
        if (me%n_extrap > 0) call add([7, me%n_extrap])
        me%report_steps = .false.
        if (present(report_step_changes)) me%report_steps = report_step_changes
        if (me%report_steps) call add([8])
        me%new_h = 0.0_wp
        if (me%m12 > 0) call add([12, me%m12])
        if (me%fixed_step) call add([12, -1])
        if (me%k18 > 0) call add([18, me%k18])
        if (me%k19 > 0) call add([19, me%k19])
        if (me%m21 > 0) call add([21, me%m21])
        call add([0])
        me%iopt = iopt(1:ni)

        ! event function work space
        if (allocated(me%gv)) deallocate (me%gv)
        if (allocated(me%gt6)) deallocate (me%gt6)
        if (allocated(me%gt7)) deallocate (me%gt7)
        allocate (me%gv(me%n_interp + me%n_extrap), me%gt6(max(1, me%n_interp)), &
                  me%gt7(max(1, me%n_extrap)), source=0.0_wp)

        me%nfe = 0
        me%event_k = 0
        me%point_k = 0
        me%kord(1) = 0
        ! errors are returned (never stop the program); the messages are
        ! printed if wanted, and available from message()
        me%core = fresh_core
        call me%core%set_message_options(print=me%print_messages, stop_on_fatal=.false.)
        call me%core%diva(me%tspecs, me%yv, me%f, me%kord, me%neq, unused, unused, &
                          size(me%tspecs), size(me%yv), size(me%f), size(me%kord), me%iopt)
        if (me%kord(1) /= 0 .and. me%kord(2) == -1 .and. me%kord(1) > 1) then
            call me%set_error('start: DIVA found an error in the setup: ' // me%core%last_message())
        else
            me%started = .true.
            me%resume = .true.    ! (reverse communication: DIVA returns after the setup)
        end if
        if (present(status)) status = me%istat

    contains

        subroutine add(v)
            !! add an option (with its arguments) to `iopt`
            integer, intent(in) :: v(:)  !! the option and its arguments
            iopt(ni+1:ni+size(v)) = v
            ni = ni + size(v)
        end subroutine add

    end subroutine start

    subroutine unused(me, tspecs, y, f, kord)
        !! the engine is used with reverse communication: never called
        use diva_core, only: diva_class
        class(diva_class), intent(inout) :: me
        real(wp) :: tspecs(*), y(*), f(*)  !! (not used)
        integer :: kord(*)                 !! (not used)
        error stop 'divalib: internal error (callback used with reverse communication)'
    end subroutine unused

    subroutine advance(me, event)
        !! Integrate to the next output point or event.
        class(diva_solver), intent(inout) :: me
        integer, intent(out) :: event  !! what happened (`DIVA_OUTPUT`, `DIVA_EVENT`, `DIVA_FINISHED`, ...)
        integer :: iflag, nstop, k

        if (.not. me%started) then
            call me%set_error('advance: start has not been called')
            event = DIVA_ERROR
            return
        end if
        me%event_k = 0
        do
            if (me%resume) call me%core%divaa(me%tspecs, me%yv, me%f, me%kord, unused, unused)
            me%resume = .true.
            select case (me%kord(2))
            case (0)
                ! ---- derivatives wanted
                if (me%n_extrap > 0) then
                    do
                        call me%eval_g(me%tspecs(1))
                        call me%core%divag(me%tspecs, me%yv, me%f, me%kord, iflag, nstop, &
                                           me%gv(me%n_interp+1:), me%gt7)
                        if (iflag /= 4) exit
                    end do
                    if (iflag > 2) cycle   ! back to the integrator without derivatives
                end if
                call me%call_derivs()
            case (1)
                ! ---- output
                k = me%kord(1)
                if ((k == 6 .or. k == 7) .and. me%n_interp + me%n_extrap > 0) then
                    do
                        call me%eval_g(me%tspecs(1))
                        call me%core%divag(me%tspecs, me%yv, me%f, me%kord, iflag, nstop, &
                                           me%gv(1:me%n_interp), me%gt6)
                        if (iflag == 1 .or. iflag == 3 .or. iflag == 8) exit
                        if (iflag /= 4) exit
                    end do
                    if (iflag == 3 .or. iflag == 8) cycle
                    if (iflag >= 5) then
                        ! an event: nstop > 0 interpolating, < 0 extrapolating
                        if (nstop > 0) then
                            me%event_k = nstop
                        else
                            me%event_k = me%n_interp - nstop
                        end if
                        event = DIVA_EVENT
                        return
                    end if
                    if (iflag == 1 .and. .not. me%every_step) cycle  ! end of step: no output wanted
                    k = me%kord(1)
                end if
                if (k == 7) cycle                       ! internal G-stop processing
                if (k == 8) then
                    ! end of a step (fixed step), or a step size change
                    if (me%fixed_step .and. me%new_h /= 0.0_wp) then
                        me%tspecs(2) = me%new_h
                        me%new_h = 0.0_wp
                    end if
                    if (.not. me%report_steps) cycle
                end if
                if (k == 6 .and. .not. me%every_step) cycle
                if (k == 5) me%point_k = me%kord(3) - 4
                if (k == 9) cycle                       ! solution dump (not used)
                event = k
                return
            case default
                ! ---- return to the caller
                if (me%kord(1) == 1) then
                    event = DIVA_FINISHED
                else if (me%kord(1) > 10 .or. me%core%fatal_error()) then
                    call me%set_error(me%core%last_message())
                    me%started = .false.
                    event = DIVA_ERROR
                else
                    me%msg = me%core%last_message()   ! the warning
                    event = DIVA_WARNING
                end if
                return
            end select
        end do
    end subroutine advance

    subroutine integrate(me, tout, y, status)
        !! Integrate to `tout` and return the solution there.  Returns early
        !! (with `status = DIVA_EVENT`) at a zero of an event function, with
        !! `y` and [[diva_solver:t]] at the event.  If DIVA gave a warning on
        !! the way (e.g. that the tolerance is too small for the precision),
        !! the integration still reaches `tout`, `status` is `DIVA_WARNING`,
        !! and [[diva_solver:message]] has the (last) warning.
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: tout     !! where the solution is wanted
        real(wp), intent(out) :: y(:)    !! the solution at `tout`
        integer, intent(out), optional :: status !! 0, `DIVA_WARNING`, `DIVA_EVENT` or `DIVA_ERROR`
        integer :: event
        logical :: warned
        if (.not. me%started) then
            call me%set_error('integrate: start has not been called')
            if (present(status)) status = DIVA_ERROR
            return
        end if
        me%tspecs(4) = tout
        me%msg = ''
        warned = .false.
        do
            call me%advance(event)
            select case (event)
            case (DIVA_FINAL, DIVA_FINISHED)
                exit
            case (DIVA_WARNING)
                warned = .true.
            case (DIVA_EVENT)
                y = me%yv(1:me%ny)
                if (present(status)) status = DIVA_EVENT
                return
            case (DIVA_ERROR)
                if (present(status)) status = DIVA_ERROR
                return
            end select
        end do
        y = me%yv(1:me%ny)
        if (present(status)) status = merge(DIVA_WARNING, 0, warned)
    end subroutine integrate

    subroutine restart(me, y)
        !! Restart the integration at the current output point (e.g. after an
        !! event where the derivatives change), optionally with a new
        !! solution `y`.  Call after an output or event.
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in), optional :: y(:)  !! the new solution (default: the current one)
        if (.not. me%started) then
            call me%set_error('restart: start has not been called')
            return
        end if
        if (me%kord(2) /= 1) then
            call me%set_error('restart: only allowed after an output or event')
            return
        end if
        if (present(y)) then
            if (size(y) /= me%ny) then
                call me%set_error('restart: size(y) must be the sum of the equation orders')
                return
            end if
            me%yv(1:me%ny) = y
        end if
        me%kord(1) = 0
    end subroutine restart

    subroutine discontinuity(me, dy)
        !! Signal a small discontinuity at the current output point: in the
        !! derivatives, or with `dy` (new y - old y) also in the solution.  This
        !! is faster than a restart.  Call after an output or event.  It is
        !! meant for small discontinuities: the error it leaves is about
        !! `|dy| * h * |df/dy|`; for larger ones use [[diva_solver:restart]]
        !! with the new `y`.
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in), optional :: dy(:)  !! the jump in the solution (new y - old y), if any
        if (.not. me%started) then
            call me%set_error('discontinuity: start has not been called')
            return
        end if
        if (me%kord(2) /= 1) then
            call me%set_error('discontinuity: only allowed after an output or event')
            return
        end if
        me%kord(1) = 0
        if (present(dy)) then
            me%kord(2) = 3
            me%yv(1:me%ny) = dy
        else
            me%kord(2) = 2
        end if
    end subroutine discontinuity

    subroutine interpolate(me, t, y, f, status)
        !! The solution at `t` by interpolation (allowed after an output or
        !! event).  `t` should be in the integrator's last step, which
        !! contains [[diva_solver:t]]; otherwise a warning is given and the
        !! values are extrapolated.
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t                  !! where the solution is wanted
        real(wp), intent(out) :: y(:)              !! the solution at `t`
        real(wp), intent(out), optional :: f(:)    !! the highest derivative of each equation at `t`
                                                   !! (`f` of the derivative routine)
        integer, intent(out), optional :: status   !! 0, or `DIVA_ERROR`
        real(wp), allocatable :: yy(:), ff(:)
        real(wp) :: tt(2)
        if (.not. me%started) then
            call me%set_error('interpolate: start has not been called')
            if (present(status)) status = DIVA_ERROR
            return
        end if
        yy = me%yv
        ff = me%f
        tt = [t, me%tspecs(2)]
        call me%core%divain(tt, yy, ff, me%kord)
        y = yy(1:me%ny)
        if (present(f)) f = ff(1:me%neq)
        if (present(status)) status = 0
    end subroutine interpolate

    real(wp) function solver_t(me) result(t)
        !! the independent variable (at the last output or event)
        class(diva_solver), intent(in) :: me
        t = 0.0_wp
        if (allocated(me%tspecs)) t = me%tspecs(1)
    end function solver_t

    function solver_y(me) result(y)
        !! the solution (at the last output or event)
        class(diva_solver), intent(in) :: me
        real(wp), allocatable :: y(:)
        if (allocated(me%yv)) then
            y = me%yv(1:me%ny)
        else
            allocate (y(0))
        end if
    end function solver_y

    real(wp) function solver_h(me) result(h)
        !! the current step size
        class(diva_solver), intent(in) :: me
        h = 0.0_wp
        if (allocated(me%tspecs)) h = me%tspecs(2)
    end function solver_h

    integer function step_count(me)
        !! the number of steps taken
        class(diva_solver), intent(inout) :: me
        integer :: id(5)
        real(wp) :: rd(3)
        call me%core%divaco(id, rd)
        step_count = id(2)
    end function step_count

    function stats(me) result(st)
        !! Statistics of the integration so far.
        class(diva_solver), intent(inout) :: me
        type(diva_stats) :: st  !! the statistics
        integer :: id(5)
        real(wp) :: rd(3)
        call me%core%divaco(id, rd)
        st%steps = id(2)
        st%evaluations = me%nfe
        st%h = me%h()
        st%max_differences = id(3)
        st%error_ratio = abs(rd(1))
        st%worst_equation = id(1)
        if (allocated(me%kord)) then
            st%orders = me%kord(4:me%neq+3)
        else
            allocate (st%orders(0))
        end if
    end function stats

    subroutine change_step(me, h)
        !! With a fixed step size ([[diva_solver:set_step]] with `fixed`): use
        !! the step size `h` from the end of the current step on.  (After a
        !! `DIVA_STEP_CHANGE` event it is used for the next step.)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: h  !! the new step size
        if (.not. me%fixed_step) then
            call me%set_error('change_step: only with a fixed step size')
            return
        end if
        if (me%started .and. me%kord(2) == 1 .and. me%kord(1) == 8) then
            me%tspecs(2) = h
        else
            me%new_h = h
        end if
    end subroutine change_step

    integer function derivative_evaluations(me)
        !! the number of calls of the derivative routine
        class(diva_solver), intent(in) :: me
        derivative_evaluations = me%nfe
    end function derivative_evaluations

    integer function event_index(me)
        !! the event function with a zero, after `DIVA_EVENT`
        class(diva_solver), intent(in) :: me
        event_index = me%event_k
    end function event_index

    integer function point_index(me)
        !! the index in `output_points` of the output, after `DIVA_POINT`
        class(diva_solver), intent(in) :: me
        point_index = me%point_k
    end function point_index

    integer function solver_group(me) result(group)
        !! In the derivative routine, with [[diva_solver:set_equation_groups]]:
        !! 0 if all the derivatives are wanted, else the group whose
        !! (predicted) derivatives are wanted.  (Values computed for other
        !! equations are ignored, so the derivatives of all the equations can
        !! always be computed.)
        class(diva_solver), intent(in) :: me
        group = me%grp
    end function solver_group

    integer function solver_status(me) result(status)
        !! 0, or the code of the last error
        class(diva_solver), intent(in) :: me
        status = me%istat
    end function solver_status

    function solver_message(me) result(message)
        !! description of the last error
        class(diva_solver), intent(in) :: me
        character(len=:), allocatable :: message
        message = ''
        if (allocated(me%msg)) message = me%msg
    end function solver_message

    subroutine dump(me, level, text)
        !! Debug print of the integrator's state (DIVADB).  `level` is DIVA's
        !! two digit LPRINT (default 44: everything).
        class(diva_solver), intent(inout) :: me
        integer, intent(in), optional :: level     !! what to print: DIVA's two digit LPRINT (default 44)
        character(len=*), intent(in), optional :: text  !! heading for the output
        integer :: lev
        lev = 44
        if (present(level)) lev = level
        if (.not. me%started) return
        if (present(text)) then
            call me%core%divadb(lev, me%tspecs, me%yv, me%f, me%kord, text)
        else
            call me%core%divadb(lev, me%tspecs, me%yv, me%f, me%kord, ' DIVA state')
        end if
    end subroutine dump

    subroutine set_messages(me, print)
        !! Whether DIVA's error messages and warnings are printed (the default).
        !! Either way the program is not stopped, and the text of the last
        !! one is available from [[diva_solver:message]].
        class(diva_solver), intent(inout) :: me
        logical, intent(in) :: print  !! print the messages?
        me%print_messages = print
        call me%core%set_message_options(print=print)
    end subroutine set_messages

    ! ---------------------------------------------------------------------

    subroutine set_error(me, msg)
        !! record an error (status `DIVA_ERROR` and the message)
        class(diva_solver), intent(inout) :: me
        character(len=*), intent(in) :: msg  !! the error message
        me%istat = DIVA_ERROR
        me%msg = msg
    end subroutine set_error

    subroutine eval_g(me, tt)
        !! evaluate the event functions
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: tt  !! the independent variable
        call me%g(me, tt, me%yv(1:me%ny), me%gv)
    end subroutine eval_g

    subroutine call_derivs(me)
        !! evaluate the derivatives.  For a group (option 18) only that
        !! group's values are kept.
        class(diva_solver), intent(inout) :: me
        real(wp) :: fsave(me%neq)
        integer :: lo, hi
        me%nfe = me%nfe + 1
        if (me%kord(1) == 3 .and. me%k18 > 0) then
            me%grp = me%kord(3) + 1
            lo = abs(me%kord(me%k18 + me%kord(3) - 1)) + 1
            hi = abs(me%kord(me%k18 + me%kord(3)))
            fsave = me%f(1:me%neq)
            call me%derivs(me, me%tspecs(1), me%yv(1:me%ny), me%f(1:me%neq))
            me%f(1:lo-1) = fsave(1:lo-1)
            me%f(hi+1:me%neq) = fsave(hi+1:me%neq)
        else
            me%grp = 0
            call me%derivs(me, me%tspecs(1), me%yv(1:me%ny), me%f(1:me%neq))
        end if
        me%grp = 0
    end subroutine call_derivs

    end module divalib
!*************************************************************************
