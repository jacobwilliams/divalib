!*************************************************************************
!>
!  Modernized version of the DIVA Variable Order Adams Method
!  Ordinary Differential Equation Solver From the MATH77 library.
!
!  When converting between precisions, don't forget to change the value
!  of KDIM set in parameter statements in a variety of routines, and to
!  adjust comments for the data statements associated with EIBND in
!  [[DIVACR]], and B in [[DIVAHC]].
!
!### Entries
!  * [[DIVA]]    Main entry for starting the package.
!  * [[DIVAA]]   Main program inside the package, calls the other routines,
!                and does checks for output, and noise.  Called by the user
!                if reverse communication is used.
!  * [[DIVABU]]  Back ups the solution to the current base time, if a step
!                that has been started must be taken over for some reason.
!  * [[DIVACO]]  Called by user to get certain information from the common
!                blocks.
!  * [[DIVACR]]  Corrects the solution, estimates errors, and selects order.
!  * [[DIVADB]]  Subroutine to assist in debugging codes.  Called by user to
!                get a formatted list of all the variables used in the
!                integration.  Not required in usual case.
!  * [[DIVADE]]  Needed only for delay differential equations.  This is called
!                by the user from the derivative subprogram.
!  * [[DIVAG]]   Required only if the user has G-Stops, i.e. places to call
!                his output subroutine where certain functions have zeroes.
!  * [[DIVAHC]]  Compute coefficients that depend on the step size history.
!  * [[DIVAIN]]  Used to interpolate to arbitrary points.
!  * [[DIVAOP]]  Used to process user option requests.
!  * [[DIVAPR]]  Used to update the differences and to predict the solution
!                at the end of the current step.
!  * DERIVS (formal) Name of subroutine to be called for computing
!  * [[OPTCHK]]  Used in checking storage allocation.
!  * [[DMESS]]   Used to output error messages and diaganostic messages.
!                (Just [[MESS]] if no floating point is output.)
!  * [[DZERO]]   Called only if [[DIVAG]] is used.  Iterates to find zeros of
!                arbitrary (continuous) functions.
!
!### Original Copyright
!
!  Copyright (c) 1996 California Institute of Technology, Pasadena, CA.
!  ALL RIGHTS RESERVED.
!  Based on Government Sponsored Research NAS7-03001.

    module diva_module

    use messages_module
    use diva_constants

    implicit none

    private

    type :: dzero_state
        !! Variables saved between the reverse communication calls of [[dzero]].
        private
        real(wp) :: div = 0.0_wp
        real(wp) :: fl = 0.0_wp
        real(wp) :: flmfb = 0.0_wp
        real(wp) :: fo = 0.0_wp
        integer  :: knkp(2) = 0
        integer  :: ks = 0
        integer  :: ktyp = 0
        integer  :: lmode = 2
        integer  :: lnlp(2) = 0
        integer  :: mact(5) = [52, 0, 0, 0, 51] !! [MEEMES, 0, 0, 0, MERET]
        integer  :: np = 0
        real(wp) :: rnd = 0.0_wp
        real(wp) :: small = 0.0_wp
        real(wp) :: xl = 0.0_wp
        real(wp) :: xlmxb = 0.0_wp
        real(wp) :: xo = 0.0_wp
        real(wp) :: xx = 0.0_wp
        real(wp) :: xxmxol = 0.0_wp
    end type dzero_state

    type, public :: diva_class
        !! The DIVA integrator.  All of the state of an integration is in
        !! an instance of this type, so several integrations can be
        !! active at the same time.
        !!
        !! The user's derivative and output routines receive the instance,
        !! so a user can extend this type to hold problem data.
        private

        ! formerly common block DIVASC: variables required for interpolation

        real(wp) :: tn = 0.0_wp !! The value of TSPECS(1) at the conclusion of the last step.
        real(wp) :: xi(kdim) = 0.0_wp !! XI(K) = TSPECS(1) - value of TSPECS(1) K steps previous.
        integer          :: iopst = 0 !! Intended for possible use in stiff equations.
        integer          :: kordi = 0 !! Order of differential equation being integrated.  If
                                      !! all orders are the same, this set once at the beginning.
        integer          :: kqmaxd = 0 !! Maximum integration order used for stiff equations.
        integer          :: kqmaxi = 0 !! Maximum integration order used for nonstiff equations.
        integer          :: ldt = 0 !! Used to keep track of state of difference table.
                                    !!
                                    !!  * -5  Used only on first step to indicate that an extra iteration
                                    !!        is desired to get a firm estimate on the error.
                                    !!  * -4  Set on initialization before there is any difference table.
                                    !!  * -3  Set just after predicting, interpolation is not allowed when
                                    !!        this value is set.
                                    !!  * -2  Set when difference table is to be updated to the end of the
                                    !!        current step, but no interpolation is to be done.  (For
                                    !!        dumping the solution.)
                                    !!  *  0  Calculations for current step are complete, it is not o.k. to
                                    !!        update the difference table.
                                    !!  *  1  Difference table has been updated to the end of the current
                                    !!        step, e.g. by doing an interpolation.
                                    !!  *  2  Set when doing a special interpolation during computation of
                                    !!        derivatives.  (For delay equations.)
        integer          :: maxdif = 0 !! Maximum differentiations required for stiff equations.
        integer          :: maxint = 0 !! Maximum integrations required.  (= max. order of
                                       !! differential equations if equations are not stiff.)
        integer          :: nkdko = 0 !! If this is nonzero (option 17), it gives the location
                                      !! in KORD() where a vector defining the order of each equation is
                                      !! specified.
        integer          :: nte = 0 !! Total number of equations being integrated = NEQ.
        integer          :: nyny = 0 !! Location in Y() where the base value for Y() is saved.
        integer          :: ndtf = 0 !! Location in F() where difference table starts.
        integer          :: numdt = 0 !! Maximum allowed number of differences available for doing an integration.

        ! formerly common block DIVAMC
        integer  :: iop(3:23) = 0 !! Values set by options 3 to 22 (the original IOP3 to IOP22),
                                  !! see [[DIVAOP]] and the DIVA documentation.  Special cases:
                                  !!
                                  !!  * IOP(6), IOP(7) number of interpolating / extrapolating
                                  !!    G-Stops (the original NGSTOP(1:2)).
                                  !!  * IOP(11) gives current step number of the method; tells how
                                  !!    many of certain coefficients must be computed.
                                  !!  * IOP(17) is used in initialization for option 17; afterwards
                                  !!    it is KEXIT, which defines actions when KORD2I = -7:
                                  !!    1 take the step over with reduced H, 2 take the step over,
                                  !!    3 do the end of step call to OUTPUT, 4 reset TMARK then as 2,
                                  !!    5 reset TMARK then as 3, 6 give the fatal error diagnostic.
                                  !!  * IOP(21) location in F of the tolerance for finding G-Stops.
                                  !!  * IOP(23) is the original IOP21S (not used).

        integer  :: icf = 0 !! Final index for current loop in DIVACR.  Required by
                            !! option 18.
        integer  :: ics = 0 !! Starting index for current loop in DIVACR.
        integer  :: idat(6) = 0 !! Used to store integer for error messages.  (Also used
                                !! in DIVAA for temporary storage of KORD(2).  (Local array in DIVAIN.)
        integer  :: igflg = 0 !! Used primarily in DIVAg, but also used in DIVA to keep
                              !! track of the state of GSTOP calculations:
                              !!
                              !!  * -2 Extrapolatory G's initialized, but not the interpolatory.
                              !!  * -1 Interpolatory G's initialized, but not the extrapolatory.
                              !!  *  0 Set when integration is started or restarted, or option setting GSTOP is set.
                              !!  *  1 Iterating to find a GSTOP.
                              !!  *  2 User told that a GSTOP was found.
                              !!  *  3 Checking G's at point where a GSTOP was located.
                              !!  *  4 Checking G's at a T output point.
                              !!  *  5 Usual case, no sign change detected.
        integer  :: igstop(2) = 0 !! IGSTOP(k) is set in DIVAg to the index of the last G
                                  !! with a 0, where k is one for an interpolatory G-Stop, and k is two
                                  !! for an extrapolatory G-Stop.
        integer  :: igtype(2) = 0 !! Array with two elements as for IGSTOP, but this saves
                                  !! a flag giving the nature of convergence to the stop:
                                  !!
                                  !!  * 0  All known G-stops completely processed.
                                  !!  * 4  Need to compute next value while iterating.
                                  !!  * 5  Got good convergence.
                                  !!  * 6  Got convergence, but not to desired accuracy.
                                  !!  * 7  Problem in getting convergence.
                                  !!  * 8  A fatal error of some type.
        integer  :: ilgrep = 0 !! Used when correction to keep track of equations that
                               !! are to use a certain error tolerance.
        integer  :: ings = 0 !! Current index for G-stop being examined in DIVAG.
        integer  :: itolep = 0 !! Used for temporary storage, and for the index of a
                               !! tolerance relative to the start of tolerances.
        integer  :: iy = 0 !! Used for the current index to the Y() array.  (Local
                           !! variable in DIVAIN used in computing IYI.)  Equivalenced to
                           !! IZFLAG in DIVAG.
        integer  :: kemax = 0 !! Index associated with equation giving the largest
                              !! value for (estimated error) / (requested error).
        integer  :: kis = 0 !! Used to check if it is time to dump the solution.
                            !! The check involves incrementing KIS at the end of the step, and
                            !! dumping the solution if KIS is 0.
                            !!
                            !!  * -1  Set in DIVAcr when it is time to dump solution
                            !!  *  0  When starting
                            !!  *  2  After being dumped.
                            !!
                            !! This is set to 1000 just after a user specified discontinuity, and
                            !! counted up from that point.
        integer  :: kmark = 0 !! Identifies the type of output associated with the next
                              !! output point specified by TSPECS.
        integer  :: kord1i = 0 !! Helps in defining the state of the integrator.
                               !! Frequently has the same value as KORD(1).  Meaning depends on the
                               !! value of KORD(2), or the value about to be assigned to KORD(2).
                               !!
                               !!  * <  0  Happens when preparing to give output with extrapolation.
                               !!  * =  0  Happens when checking F at points for noise test.
                               !!  * =  1  (KORD(2)=-1)  End of integration has been reached.
                               !!  * =  1  (KORD(2)= 0)  Computing first predicted derivative.
                               !!  * =  1  (KORD(2)= 1)  Output for initial point.
                               !!  * =  2  (KORD(2)=-1)  Giving diagnostic for noise limiting precision.
                               !!  * =  2  (KORD(2)= 0)  Computing corrected derivative.
                               !!  * =  2  (KORD(2)= 1)  Output for TSPECS(3).
                               !!  * =  3  (KORD(2)=-1)  Diagnostic for step size reduction too fast.
                               !!  * =  3  (KORD(2)= 0)  Computing variational derivative.
                               !!  * =  3  (KORD(2)= 1)  Output for TSPECS(4).
                               !!  * =  4  (KORD(2)=-1)  Error, discontinuity.
                               !!  * =  4  (KORD(2)= 1)  Output for certain number of steps.
                               !!  * =  5  (KORD(2)= 0)  Get initial derivatives for stiff equations.
                               !!  * =  5  (KORD(2)= 1)  Extra output from TSPECS.
                               !!  * =  6  (KORD(2)= 1)  End of step output.
                               !!  * =  7  (KORD(2)= 0)  Evaluate G before extrapolated output point.
                               !!  * =  7  (KORD(2)= 1)  Evaluate G before extrapolated output point.
                               !!    (Also used when checking for other G's after
                               !!    finding one.)
                               !!  * =  8  (KORD(2)= 1)  Tell user step size has changed.
                               !!  * =  9  (KORD(2)= 1)  Request for user to save solution.
                               !!  * = 11  (KORD(2)=-1)  Error, step size too small at end of start.
                               !!  * = 12  (KORD(2)=-1)  Error, step size is too small.
                               !!  * = 13  (KORD(2)=-1)  Error, output points specified badly.
                               !!  * = 21  (KORD(2)=-1)  H too small to give reasonable change when added
                               !!    to T.
                               !!  * = 22  (KORD(2)=-1)  Error, bad tolerance.
                               !!  * = 23  (KORD(2)=-1)  Set after message for a fatal error.
                               !!  * = 24  Set on error message in DIVA, along with KORD2I = -4.
                               !!
                               !! Also used as an index into MLOC in DIVAA when an error is being
                               !! processsed, see MLOC below.
        logical  :: usrret = .false. !! Set when a return is made to the user because
                                     !! KORD(1) was set < 0 in DIVAF or DIVAO. On the next
                                     !! call, KORD(1) is restored so the integration continues.
        integer  :: kord2i = 0 !! Helps in defining the state of the integrator.
                               !! Frequently has the same value as KORD(2).
                               !!
                               !!  * -3  Set in DIVAg, to get a derivative evaluation.
                               !!  * -2  Set in DIVAg, to get another entry to OUTPUT.
                               !!  * -1  Return to calling program, done, interrupt, or got an error.
                               !!  *  1  Calling OUTPUT or returning to user for OUTPUT type action.
                               !!  *  0  Calling DERIVS or returning to user for DERIVS type action.
                               !!  * -4  Error message in DIVA and in DIVAop, along with KORD1I = 24.
                               !!  * -5  Starting
                               !!  * -6  Starting, getting the initial derivative value or derivatives
                               !!    for the noise test.
                               !!  * -7  Done some extrapolation, KEXIT defines the action to take.
                               !!     Set in DIVAg to activate KEXIT action in DIVA.
                               !!  * -8  Set when user has requested adjustment of the difference
                               !!    tables for a discontinutiy.
        integer  :: kpred = 0 !! Value assigned to KORD1I when getting a predicted
                              !! derivative.  (1 used now, 5 planned for use with stiff equations.)
        integer  :: kqdcon = 0 !! Number of coefficients computed with constant step
                               !! size for stiff equations.
        integer  :: kqicon = 0 !! Number of coefficients computed with constant step
                               !! size for nonstiff equations.
        integer  :: kqmaxs = 0 !! Maximum integration order for equations that have
                               !! some limit on the error that can be committed.
        integer  :: kqmxds = 0 !! Used to save KQMAXD in case step is repeated and the
                               !! solution must be dumped.
        integer  :: kqmxil = 0 !! Value of KQMAXI the last time integration coefficients
                               !! were computed.
        integer  :: kqmxip = 0 !! = KQMAXI + MAXINT, for computing integration coeffs.
        integer  :: kqmxis = 0 !! Used to save KQMAXI in case step is repeated and the
                               !! solution must be dumped.
        integer  :: ksc = 0 !! Number of steps that have been taken with a constant
                            !! step size.
        integer  :: ksout = 0 !! When KSTEP reaches this value, the output routine is
                              !! called with KORD(1) = 4.  The default value is a very large number.
        integer  :: ksstrt = 0 !! Set when ending one derivative per step to KSTEP + 2.
                               !! Checked later in DIVAHC to decide whether to set the step changing
                               !! factors to their nominal values.
        integer  :: kstep = 0 !! Number of steps taken since the start of integration.
        integer  :: lex = 0 !! Indicates how to get values at next output point:
                            !!
                            !!  * -1  Extrapolate
                            !!  *  0  Interpolate (The usual case.)
                            !!  *  1  Integrate to the output point, integration is not continued.
        integer  :: linc = 0 !! Used to indicate state of step size selection.
                             !!
                             !!  * -10 After computed derivatives at base time, after computing other
                             !!    extra derivatives for the noise test.
                             !!  * -9  After computed second extra derivative for noise test.
                             !!  * -8  After computed first extra derivative for noise test.
                             !!  * -7  Dumping the solution and then doing a user initiated restart,
                             !!    or getting ready to compute extra derivatives for the noise
                             !!    test.
                             !!  * -6  Dumping the solution before a restart.
                             !!  * -5  Set on the first step, and also set when dumping the solution
                             !!    after a discontinuity.
                             !!  * -4  Repeat step with no change in the step size.
                             !!  * -3  Set when the error tolerance is set improperly.
                             !!  * -2  User has complete control of selecting the step size.
                             !!  * -1  Step is being repeated.
                             !!  *  0  Step size is not to be increased on this step.
                             !!  * k>0 Step size can be increased by HINCC**k.
        integer  :: lincd = 0 !! Value of smallest k for which HINCC**k >= 2.
                              !! (=-2 if user is specifying all step size changes.)
        integer  :: lincq = 0 !! Value of smallest k for which HINCC**k >= 4.
        integer  :: lsc = 0 !! Indicates if starting or if noise may be present.
                            !!
                            !!  * k<0 -k steps have been taken for which noise appears to be limiting the precision.
                            !!  * 0   Usual case
                            !!  * 1   Doing 1 derivative per step after initial part of start.
                            !!  * 2   Used as flag that it is time to set LSC=0.
                            !!  * 3   Third step, hold the order constant.
                            !!  * 4   Second step, increase orders from 2 to 3.
                            !!  * 5   First step, third time through the first step (if required).
                            !!  * 6   First step, second time through.
                            !!  * 7   First step, first time through.
                            !!  * 8   Set on initialization.
        integer  :: maxkqd = 0 !! Largest integration order allowed for stiff equations.
        integer  :: maxkqi = 0 !! Largest integ. order allowed for nonstiff equations.
        integer  :: method = 0 !! Defines kind of methods being used.
                               !!  * -1  Only stiff equations are being integrated.
                               !!  *  0  Only nonstiff equations are being integrated.
                               !!  *  1  Both kinds of methods are required.
        integer  :: ne = 0 !! Number of equations in the first group.  (=NTE if
                           !! option 18 is not used.)
        integer  :: neptol = 0 !! Used for temporary storage and to save the value of
                               !! ITOLEP for error messages.
        integer  :: ng = 0 !! Used in DIVAg for the number of g's in the current context.
        integer  :: ngtot = 0 !! NGTOT(1) gives the number of interpolating G-Stops,
                              !! and NGTOT(2) gives the number of extrapolating G-Stops.
        integer  :: noiseq = 0 !! max(2, order of equation for which (error estimate)/
                               !! (error requested) is a maximum).
        integer  :: noutko = 0 !! If nonzero, gives the index in KORD where information
                               !! on what equations are to be included in the diagnostic output is
                               !! given.   See option 10.
        integer  :: ntolf = 0 !! First location in F() where tolerance specifying
                              !! accuracy desired is stored.
        integer  :: ny = 0 !! Total order of the system.
        real(wp) :: alpha(kdim) = 0.0_wp !! Array with I-th entry = (current step size) / XI(I).
                                         !! Used in computing integration coefficients.
        real(wp) :: beta(kdim+1) = 0.0_wp !! Array with I-th entry = product (K=1,I-1) of
                                          !! (current (XI(K)) / XI(K) from previous step), BETA(1)=1. Used in
                                          !! updating the difference tables.
        real(wp) :: d(maxstf+maxord,maxord) = 0.0_wp !! Array to be used later to store coefficients for
                                                     !! integrating stiff equations.
                                                     !! derivatives.  Not used if option 13 is set.
        real(wp) :: dnoise = 0.0_wp !! Used in determining if noise is limiting the
                                    !! precision.  It is usually |highest difference used in correcting|
                                    !! of the equation with the largest error estimate.
        real(wp) :: ds(maxstf+maxord, maxord) = 0.0_wp !! Array to be used later to store coefficients for
                                                       !! estimating errors when integrating stiff equations.
        real(wp) :: eave = 0.0_wp !! This is a weighted average of past values of EIMAX.
                                  !! It is adjusted to account for expected changes due to step changes.
        real(wp) :: eimax = 0.0_wp !! Estimate of (error estimate / error requested) if the
                                   !! step size should be increased.
        real(wp) :: eimin = 0.0_wp !! An error estimate is small enough to allow a step
                                   !! increase if the estimate of ((error with the step size increased) /
                                   !! (error requested)) is less than EIMIN.
        real(wp) :: emax = 0.0_wp !! Largest value computed for (error estimate) / (error
                                  !! requested).
        real(wp) :: erep = 0.0_wp !! If EMAX > EREP, a step is repeated.  Ordinarily
                                  !! this has the value .3.  This is set < 0 if the error tolerance is
                                  !! specified improperly, and is set to a large value if the user
                                  !! requests complete control over the step size.  EREP is also set
                                  !! < 0 after a user specified discontinuity.
        real(wp) :: fdat(11) = 0.0_wp !! Used to store data for error messages.  (Local array in
                                      !! DIVAIN.)
        real(wp) :: g(kdim,maxord) = 0.0_wp !! Integration coefficients used for predicting solution.
                                            !! G(I, J) gives the I-th coefficient for integrating a J-th order
                                            !! differential equation.  G(1, 1) is equal to the step size.
        real(wp) :: gs(kdim) = 0.0_wp !! Integration coefficients used in estimating errors.
        real(wp) :: hc = 0.0_wp !! Ratio of (new step size) / (old step size)
        real(wp) :: hdec = 0.0_wp !! Default value to use for HC when reducing the step
                                  !! size.  (Values closer to 1 may be used some of the time.)
        real(wp) :: hinc = 0.0_wp !! Default value to use for HC when increasing the step
                                  !! size.  (Values closer to 1 may be used some of the time.)
        real(wp) :: hincc = 0.0_wp !! Actual value used for default value of HC when
                                   !! increasing the step size.  Set to HINC after start is considered
                                   !! complete.  During the start HINCC is set to 1.125.
        real(wp) :: hmax = 0.0_wp !! Largest value allowed for abs(step size).  Default
                                  !! value is a very large number.
        real(wp) :: hmaxp9 = 0.0_wp !! .9 * HMAX.
        real(wp) :: hmin = 0.0_wp !! Smallest value allowed for abs(step size).  Default
                                  !! value is 0.
        real(wp) :: rbq(kdim) = 0.0_wp !! Array containing data for the preliminary noise test.
        real(wp) :: robnd = 0.0_wp !! Used to influence the selection of integration order.
                                   !! The larger ROBND, the harder it is to increase the order and the
                                   !! easier it is to decrease it.
        real(wp) :: sigma(kdim) = 0.0_wp !! The k-th entry of this array contains a factor that
                                         !! gives the amount the k-th difference is expected to increase if the
                                         !! step size in increased.  These numbers get bigger it there is a past
                                         !! history of increasing the step size.
        real(wp) :: snoise = 0.0_wp !! Value used in comparison with RBQ() on equation with
                                    !! largest value for (error estimate) / (error requested).
        real(wp) :: tg(2) = 0.0_wp !! TG(1) gives the last value of TSPECS(1) for which an
                                   !! interpolatory G-Stop has been computed.  TG(2) is defined similarly
                                   !! for extrapolatory G-Stops.
        real(wp) :: tgstop(2) = 0.0_wp !! TGSTOP(1) gives the value of TSPECS(1) where the last
                                       !! 0 for an interpolatory G-Stop was found.  TGSTOP(2) is defined
                                       !! similarly for extrapolatory G-Stops.
        real(wp) :: tmarka(2) = 0.0_wp !! TMARKA(1) = TMARK, location of the next output point.  TMARKA(2) =
                                       !! TMARKX, location of the next output point to be found using
                                       !! integration or extrapolation.
        real(wp) :: tolg = 0.0_wp !! Tolerance to pass to dzero when locating G-Stops.
        real(wp) :: tout = 0.0_wp !! Location of next output point defined by value of
                                  !! TSPECS(3).  Such output is given with KORD(1) = 2.
        real(wp) :: v(kdim+maxord) = 0.0_wp !! Array used in computing integration coefficients.

        ! saved from one call to the next in DIVAA
        real(wp) :: sigmas = 0.0_wp  !! Saved value of SIGMA(k) from the last step, where k =
                                     !! integration order on last step.
        real(wp) :: aa_tp = 0.0_wp   !! temporary storage in DIVAA
        real(wp) :: aa_tp1 = 0.0_wp  !! temporary storage in DIVAA
        real(wp) :: aa_tp2 = 0.0_wp  !! temporary storage in DIVAA
        real(wp) :: aa_tp3 = 0.0_wp  !! temporary storage in DIVAA
        real(wp) :: aa_tps1 = 0.0_wp !! temporary storage in DIVAA
        real(wp) :: aa_tps2 = 0.0_wp !! temporary storage in DIVAA
        real(wp) :: disadj = 0.0_wp  !! Value of stepsize when discontinuity is indicated.
        integer  :: ldis = 0         !! Count of steps since user flagged a discontinuity.

        ! saved in DIVACR
        integer  :: koutko = 0 !! Used in DIVACR to track where output is wanted.
        integer  :: lkqmax = 0 !! Max integration order on last step (DIVACR).

        ! saved in DIVAHC
        real(wp) :: hc_gg(maxord - 1 + 1/maxord) = 0.0_wp !! Array of length = max. differential
                                                          !! equation order, used in DIVAHC.
        real(wp) :: hc_w(kdim+maxord) = 0.0_wp !! Array used in computing integration coefficients.

        ! saved in DIVAOP
        integer  :: iopts(23) = [0,0,0,500000,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0] !! Current
                                     !! default values of the options.
        integer  :: liopt = 0        !! Value of the last index in IOPT on the last call.

        ! saved in DIVAG
        real(wp) :: gold = 0.0_wp  !! Previous value for element of G whose zero search is active.
        real(wp) :: told = 0.0_wp  !! Value of TSPECS(1) on one side of a zero.
        real(wp) :: tsave = 0.0_wp !! Value of TSPECS(1) before starting the search for a 0.

        type(dzero_state) :: zs !! state of the [[dzero]] zero finder used for G-Stops.

    contains
        private
        procedure, public :: diva
        procedure, public :: divaa
        procedure, public :: divaco
        procedure, public :: divadb
        procedure, public :: divag
        procedure, public :: divain
        procedure, public :: divaop
    end type diva_class

    abstract interface
        subroutine diva_func(me, tspecs, y, f, kord)
            !! User-supplied derivative (DIVAF) or output (DIVAO) subroutine.
            !! See the DIVA documentation for the meaning of each argument.
            !! `tspecs(1)` is the independent variable `t`, and `kord(1)`
            !! indicates what action is required.
            import :: wp, diva_class
            implicit none
            class(diva_class), intent(inout) :: me !! the solver calling this routine
            real(wp) :: tspecs(*)
            real(wp) :: y(*)
            real(wp) :: f(*)
            integer  :: kord(*)
        end subroutine diva_func
    end interface
    public :: diva_func

    contains
!*************************************************************************

!*************************************************************************
!>
!  Main routine.
!
!### Notes
!
!```
!++S Default KDIM = 16
!++  Default KDIM = 20
!++  Default MAXORD = 2, MAXSTF = 1
!++  Default INTEGO, VAREQ, OUTPUT, DUMP, GSTOP, EXTRAP
!++  Default STIFF=.F., ARGM=.F., ERRSTO=.F.
!```
!
!### History
!  * 2015-03-15 DIVA  Krogh  Removed extra call divabu after noise test
!  * 2015-03-15 DIVA  Krogh  Forced restart needs more reduction in h.
!  * 2010-02-20 DIVA  Krogh  Fixed calling DIVAOP with array other than F
!  * 2009-11-03 DIVA  Krogh  Added option 11, more variables initialized.
!  * 2009-10-30 DIVA  Krogh  Gave KSSTRT and ROBND initial values.
!  * 2009-10-30 DIVA  Krogh  Fixed reference to undefined location in F.
!  * 2009-10-21 DIVA  Krogh  Got rid of NaN in diag. print when LSC=3.
!  * 2009-10-15 DIVA  Krogh  A few changes on how noise is handled.
!  * 2002-11-12 DIVA  Krogh  Fixed problem integrating to final output pt
!  * 2002-08-29 DIVA  Krogh  Added test for invalid HMIN/HMAX.
!  * 2002-07-26 DIVA  Krogh  Added KOUTKO to fully support Option 10.
!  * 2002-05-14 DIVA  Krogh  Fix starting prob. for Option 18.
!  * 2002-05-13 DIVA  Krogh  Put exponent letter in  numbers missing them
!  * 2002-05-12 DIVA  Krogh  Added error message for bad option 5 usage.
!  * 2001-09-07 DIVA  Krogh  Changes to allow user tol on G-Stops.
!  * 2001-05-25 DIVA  Krogh  Minor change for making .f90 version.
!  * 2001-05-18 DIVA  Krogh  Less computing with no error test
!  * 2001-05-17 DIVA  Krogh  Fixed so with no error test can't start dump
!  * 2001-04-24 DIVA  Krogh  Inserted comments from ivacom.
!  * 2000-12-01 DIVA  Krogh  Removed (some of) unused C1, MAXSTF, METEXT.
!  * 1999-12-28 DIVA  Krogh  Saved S in DIVACR for output consistency.
!  * 1999-08-19 DIVA  Krogh  Removed superfluous test above label 3520.
!  * 1997-04-22 DIVA  Krogh  Got rid of assigned go to's. F=0 if diag.
!  * 1996-08-26 DIVA  Krogh  Initialize F to 0 if dumping solution.
!  * 1996-08-23 DIVA  Krogh  Print TN not TSPECS(1) in error messages.
!  * 1996-05-30 DIVA  Krogh  Changed DERIVS/OUTPUT to  DIVAF/DIVAO.
!  * 1996-04-27 DIVA  Krogh  Changes to use .C. and C%%.
!  * 1996-03-30 DIVA  Krogh  Added external statement.
!  * 1996-03-25 DIVA  Krogh  Introduced TEXT1 to comply with F77.
!  * 1996-02-27 DIVA  Krogh  Fixed so DUMP not affected by ignored eqs.
!  * 1995-12-18 DIVA  Krogh  Fixed so no solution dump on 0 length integ.
!  * 1995-11-09 DIVA  Krogh  Fixed so char. data at col. 72 is not ' '.
!  * 1995-06-19 DIVA  Krogh  Fixed prob. with discon. just after restart.
!  * 1995-05-09 DIVA  Krogh  Fixed G-Stop/discontinuity code interaction
!  * 1995-04-26 DIVA  Krogh  Use KQMAXS instead of KQMAXI when LDIS>1000.
!  * 1995-04-26 DIVA  Krogh  Keep current KQL on discontinutiy.
!  * 1994-12-16 DIVA  Krogh  Fixed option 12 with K12 < 0.
!  * 1994-11-11 DIVA  Krogh  Declared all vars.
!  * 1994-11-02 DIVA  Krogh  Changes to use M77CON
!  * 1994-09-08 DIVA  Krogh  Added CHGTYP code.
!  * 1994-07-11 DIVA  Krogh  Fix to get same state with/without var. eqs.
!  * 1994-03-07 DIVA  Krogh  Allow larger order in single precision.
!  * 1994-01-14 DIVA  Krogh  Minor change to allow changing TFINAL.
!  * 1993-04-27 DIVA  Krogh  Additions for Conversion to C.
!  * 1993-04-12 DIVA  Krogh  Converted to use slightly altered MESS.
!  * 1993-04-12 DIVA  Krogh  Fixed LSC so sol. saved when HMAX is small.
!  * 1992-10-13 DIVA  Krogh  Fixed G-Stop/discontinuity code interaction.
!  * 1992-09-21 DIVA  Krogh  Fixed bug in discontinuity code.
!  * 1992-09-09 DIVA  Krogh  Fixed bug - Var. Eqs. with discontinuities.
!  * 1992-08-07 DIVA  Krogh  Storage map printed only if option 10 /= 0
!  * 1992-07-16 DIVA  Krogh  Restored correct discontinuity code.
!  * 1992-06-16 DIVA  Krogh  Eliminate reuse of storage for option 12.
!  * 1992-04-08 DIVA  Krogh  Removed unused labels, 1020, 2120.
!  * 1992-03-30 DIVA  Krogh  Fixed bug in DIVAOP error message.
!  * 1992-03-12 DIVA  Krogh  Simplified DIVABU, more digits in B's.
!  * 1992-01-16 DIVA  Krogh  Fixed minor bug in error messages.
!  * 1991-12-03 DIVA  Krogh  Major change for improved error checks.
!  * 1991-06-17 DIVA  Krogh  Fixed bug in checking storage allocation.
!  * 1991-04-11 DIVA  Krogh  Fixed minor bug re. option 12 in DIVAOP.
!  * 1991-03-28 DIVA  Krogh  Removed check at label 650 for KORD2I<0.
!  * 1991-02-08 DIVA  Krogh  Changed some floats to generics
!  * 1990-11-08 DIVA  Krogh  Fixed bug on TSPECS on discon.
!  * 1990-09-14 DIVA  Krogh  Fixed bug when discon. and sol. save.
!  * 1990-09-13 DIVA  Krogh  Increased dimension of BETA by 1.
!  * 1990-09-13 DIVA  Krogh  Added one more poss. on rel. error test.
!  * 1990-09-11 DIVA  Krogh  Recent change messed up getting dump output.
!  * 1990-06-05 DIVA  Krogh  Fixed bug in noise test, comments in IVACOM.
!  * 1990-05-08 DIVA  Krogh  Fixed new bug when TMARK hit in DIVAG.
!  * 1990-04-17 DIVA  Krogh  Fixed minor problem in DIVAIN error msg.
!  * 1990-04-10 DIVA  Krogh  Fixed interaction between discon. & dump.
!  * 1990-03-23 DIVA  Krogh  Fixed bug on option "-2", see 1989-12-07.
!  * 1990-03-20 DIVA  Krogh  Fixed rarely occuring loop.
!  * 1990-01-29 DIVA  Krogh  Removed unneeded labels.
!  * 1989-12-14 DIVA  Krogh  Saved common block DIVAEV.
!  * 1989-12-07 DIVA  Krogh  Added option "2" to DIVAOP.
!  * 1989-11-09 DIVA  Krogh  Made GG a save var. in DIVAHC
!  * 1989-08-21 DIVA  Krogh  Fix out of bounds ref. to V in DIVABU
!  * 1989-07-26 DIVA  Krogh  Fix bug in initial dim. check
!  * 1989-07-21 DIVA  Krogh  Code for integrating discontinuities
!  * 1987-12-07 DIVA  Krogh  Initial code.

!### Common variables and local variables
! ALPHA  (DIVAMC) Array with I-th entry = (current step size) / XI(I).
!   Used in computing integration coefficients.
! B      (DIVAHC) Array used to get started on computing integration
!   coefficients.  B(K) = 1. / (K*(K+1))
! BAKMIN (DIVADE) The largest delay at the initial point.
! BETA   (DIVAMC) Array with I-th entry = product (K=1,I-1) of
!   (current (XI(K)) / XI(K) from previous step),  BETA(1)=1.  Used in
!    updating the difference tables.
! C      (DIVAIN) Array used to hold integration/interpolation coeffs.
! C0     Parameter = 0. (in DIVAA,DE,CR,A,G,HC,IN,OP,PR)
! C1     Parameter = 1. (in DIVA,A,CR,DA,HC,IN,OP)
! C10    Parameter = 10. (in DIVAA,CR,OP)
! C1000  Parameter = 1000. (in DIVACR)
! C16    Parameter = 16. (in DIVAA,OP)
! C1M3   Parameter = .001 (in DIVAA)
! C1M5   Parameter = .00001 (in DIVAA)
! C1P125 Parameter = 1.125 (in DIVAA,HC,OP)
! C1P3   Parameter = 1.3 (in DIVAA)
! C1P4   Parameter = 1.4 (in DIVACR)
! C2     Parameter = 2. (in DIVAA,DE,BU,CR,IN,OP)
! C20    Parameter = 20. (in DIVACR)
! C2P5M3 Parameter = .0025 (in DIVAA)
! C4     Parameter = 4. (in DIVACR,OP)
! C40    Parameter = 40. (in DIVACR)
! C4096  Parameter = 4096. (in DIVAA)
! C6     Parameter = 6. (in DIVAA)
! C8M3   Parameter = .008 (in DIVAA)
! CM2    Parameter = -2. (in DIVACR)
! CM8    Parameter = -8. (in DIVACR)
! CMP5   Parameter = -.5 (in DIVACR)
! CMP75  Parameter = -.75 (in DIVAOP)
! CP0625 Parameter = .0625 (in DIVAA)
! CP1    Parameter = .1 (in DIVAA,CR,DA,HC)
! CP125  Parameter = .125 (in DIVACR)
! CP25   Parameter = .25 (in DIVAA,CR,DE,OP)
! CP3    Parameter = .3 (in DIVAA,OP)
! CP4    Parameter = .4 (in DIVAA)
! CP5    Parameter = .5 (in DIVAA,CR,DA,DE,HC,OP)
! CP5625 Parameter = .5625 (in DIVAHC)
! CP625  Parameter = .625 (in DIVAOP)
! CP75   Parameter = .75 (in DIVACR,OP)
! CP8    Parameter = .8 (in DIVACR)
! CP875  Parameter = .875 (in DIVAA, OP)
! CP9    Parameter = .9 (in DIVAOP)
! CP9375 Parameter = .9375 (in DIVACR)
! CQ3125 Parameter = .03125 (in DIVACR)
! CRBQI  Parameter = .421875 (in DIVAHC)  Initial val for computing RBQ.
! CSUM   (DIVAIN) Array used to contain partial sums of the integration
!   coefficients.  This is used to corrrect for a difference table that
!   has not yet been updated.
! D      (DIVAMC) Array to be used later to store coefficients for
!   integrating stiff equations.
!   derivatives.  Not used if option 13 is set.
! DISADJ (DIVAA) Value of stepsize when discontinuity is indicated.
! DNOISE (DIVAMC) Used in determining if noise is limiting the
!   precision.  It is usually |highest difference used in correcting|
!   of the equation with the largest error estimate.
! DS     (DIVAMC) Array to be used later to store coefficients for
!   estimating errors when integrating stiff equations.
! DVC2   (DIVADB) Array used for output of variables HC to TOUT in
!   common block DIVAMC.
! E      (DIVACR) (Estimated error) / (Requested accuracy)
! EAVE   (DIVAMC) This is a weighted average of past values of EIMAX.
!   It is adjusted to account for expected changes due to step changes.
! EEPS10 (DIVAEV) = 10. * (machine epsilon).
! EEPS16 (DIVAEV) = 16. * (machine epsilon).
! EEPS2  (DIVAEV) =  2. * (machine epsilon).
! EEPT75 (DIVAEV) = (machine epsilon) ** (.75)
! EI     (DIVACR) Estimate for what E would be if step size increased.
! EIBND  (DIVACR) Array containing limits on the estimated error with
!   the stepsize increased.  This array tends to make the code a little
!   more conservative on step size increases at low order.
! EIMAX  (DIVAMC) Estimate of (error estimate / error requested) if the
!   step size should be increased.
! EIMIN  (DIVAMC) An error estimate is small enough to allow a step
!   increase if the estimate of ((error with the step size increased) /
!   (error requested)) is less than EIMIN.
! EIMINO (DIVAA) Set to C8M3 and never changed.  When step size is being
!   reduced if EIMIN <= EIMINO then the reduction factor is set to
!   CP875.  This variable could be a parameter.
! EMAX   (DIVAMC) Largest value computed for (error estimate) / (error
!   requested).
! EOVEP2 (DIVAEV) = EEPS2 * (largest floating point number).
! EPS    (DIVACR) Current absolute error tolerance.  Also used for
!   temporary storage when computing the desired value of EPS.
! ERCOEF (DIVACR) (Error coefficient from formula) / EPS
! EREP   (DIVAMC) If EMAX > EREP, a step is repeated.  Ordinarily
!   this has the value .3.  This is set < 0 if the error tolerance is
!   specified improperly, and is set to a large value if the user
!   requests complete control over the step size.  EREP is also set
!   < 0 after a user specified discontinuity.
! EROV10 (DIVAEV) = 10. / (largest floating point number).
! ETA    (DIVAIN) Array used in computing integration/interp. coeffs.
! EVC    (DIVADB) Array used for output of variables EEPS2 to EROV10 in
!   common block DIVAEV.
! EXR    (DIVAA) Set to CP1 and never changed.  If it is estimated the
!   the (error estimate) / (error requested) on the next step will be
!   >= EXR then the step size is reduced.  Could be a parameter.
! F      (formal) Array used to store derivative values, the difference
!   tables, error tolerance requests, and values used by some other
!   options. (in DIVA,A,BU,CR,DA,DB,G,IN,PR)
! FDAT  (DIVAMC) Used to store data for error messages.  (Local array in
!   DIVAIN.)
! FOPT  (formal) in DIVAOP.  Passed as place to save floating point data
!   for options.  This package passes F in for FOPT when calling DIVAOP.
! G      (DIVAMC) Integration coefficients used for predicting solution.
!   G(I, J) gives the I-th coefficient for integrating a J-th order
!   differential equation.  G(1, 1) is equal to the step size.
! GAMMA  (DIVAIN) Array used in computing integration/interp. coeffs.
! GG     (DIVAHC) Array of length = max. differential equation order
!   allowed by code - 1.  GG(K) = (HH**(K+1)) / K!
! GNEW   (formal) in DIVAG.  Current value for vector function g, whose
!   zeroes are to be found.
! GOINT  (DIVACR) Used for assigned go to used in computing integration
!   coefficients.
! GOLD   (DIVAG) Previous value for element of G whose zero search is
!   active.
! GS     (DIVAMC) Integration coefficients used in estimating errors.
! GT     (formal) in DIVAG.  Previous value of GNEW.
! HC     (DIVAMC) Ratio of (new step size) / (old step size)
! HDEC   (DIVAMC) Default value to use for HC when reducing the step
!   size.  (Values closer to 1 may be used some of the time.)
! HH     Equivalenced to G(1,1) = current step size in DIVAA,CR,DA,G,HC.
! HI     (DIVAIN) Step length from the base value of the independent
!   variable for the interpolation.
! HINC   (DIVAMC) Default value to use for HC when increasing the step
!   size.  (Values closer to 1 may be used some of the time.)
! HINCC  (DIVAMC) Actual value used for default value of HC when
!   increasing the step size.  Set to HINC after start is considered
!   complete.  During the start HINCC is set to 1.125.
! HMAX   (DIVAMC) Largest value allowed for abs(step size).  Default
!   value is a very large number.
! HMAXP9 (DIVAMC) .9 * HMAX.
! HMIN   (DIVAMC) Smallest value allowed for abs(step size).  Default
!   value is 0.
! HNEW   (DIVADE) Value of step size when iterating at initial point
!   for delay differential equations.
! I      Used for temporary storage. (DIVAA,BU,CR,DA,DE,G,IN,OP,PR)
! IA     (DIVAOP) absolute value of first integer stored for an option.
! ICF    (DIVAMC) Final index for current loop in DIVACR.  Required by
!   option 18.
! ICI    (DIVAIN) Temporary index, = 0 for interpolation, 1 or 0 for
!   differentiation, and d-1, d-2, ... 0 for integration, where d is the
!   order of the differential equation.  Index of first location
!   in C() used is ICI + an offset.
! ICS    (DIVAMC) Starting index for current loop in DIVACR.
! ID     (formal) Array use to contain integer data from common.  Values
!   are returned in locations 1 to 5 as follows.
!   1    KEMAX = Index of equation with largest error estimate
!   2    KSTEP = Current step number
!   3    NUMDT = Number of differences used for each equation
!   4            Reserved for future use
!   5            Reserved for future use
! IDAT   (DIVAMC) Used to store integer for error messages.  (Also used
!   in DIVAA for temporary storage of KORD(2).  (Local array in DIVAIN.)
! IDE    (DIVADE - formal) Array used to contain past information so
!   that delays can stretch back indefinitely.  If the first location is
!   0, then any interpolations requested must be in the range of the
!   current difference tables.  At present, only the value 0 is allowed
!   in IDE(1).  This array is intended for the support of saving long
!   past histories.  IDE(2) must contain the declared dimension of WDE.
! IDEF   (DIVADE -- formal) Flag giving indicaion of what is going on.
!   = 0  User should compute derivatives and return to the main
!        integrator.
!   = 1  Code is computing additional values in order to get past data
!        necessary for starting.  User should compute derivatives and
!        call DIVADE.
!   < 0  Indicates an error condition.  If DIVADE is called without
!        changing the value of IDEF, the integration is stopped and an
!        error message printed.  Possible error flags are:
!    -1  Difference tables do not span back far enough to compute the
!        past values of Y needed.
!    -2  There is not enough space in WDE to get the required starting
!        values.
! IDIMF  (formal) Declared dimension of F().
! IDIMK  (formal) Declared dimension of KORD().
! IDIMT  (formal) Declared dimension of TSPECS().
! IDIMY  (formal) Declared dimension of Y().
! IDT    (DIVAIN) Used as a base index into the difference table.
! IFLAG  (formal in DIVAG) Used for communication with user.
!   = 1  Continue as if DIVAG was not called.
!   = 2  Check KORD(1) as one would do at start of OUTPUT if no G-Stops
!        were present. (Exit if in DERIVS.)
!   = 3  Return to the integrator.
!   = 4  Compute G and return to DIVAG.
!   = 5  A G-Stop has been found, and NSTOP gives its index.  (If NSTOP
!        < 0, the stop was an extrapolating stop.)
!   = 6  Same as 5, but requested accuracy was not met.
!   = 7  Same as 5, but there is a probable error in computing G.
!   = 8  Fatal error of some type.  (An error message has been printed.)
! IG     (DIVAG)  IG = KORD(2) on the initial entry (0 for extrapolating
!   G-Stops, and 1 for interpolating).
! IGFLG  (DIVAMC) Used primarily in DIVAg, but also used in DIVA to keep
!   track of the state of GSTOP calculations.
!   = -2 Extrapolatory G's initialized, but not the interpolatory.
!   = -1 Interpolatory G's initialized, but not the extrapolatory.
!   =  0 Set when integration is started or restarted, or option setting
!        GSTOP is set.
!   =  1 Iterating to find a GSTOP.
!   =  2 User told that a GSTOP was found.
!   =  3 Checking G's at point where a GSTOP was located.
!   =  4 Checking G's at a T output point.
!   =  5 Usual case, no sign change detected.
! IGSTOP (DIVAMC) IGSTOP(k) is set in DIVAg to the index of the last G
!   with a 0, where k is one for an interpolatory G-Stop, and k is two
!   for an extrapolatory G-Stop.
! IGTYPE (DIVAMC) Array with two elements as for IGSTOP, but this saves
!   a flag giving the nature of convergence to the stop.
!   = 0  All known G-stops completely processed.
!   = 4  Need to compute next value while iterating.
!   = 5  Got good convergence.
!   = 6  Got convergence, but not to desired accuracy.
!   = 7  Problem in getting convergence.
!   = 8  A fatal error of some type.
! IHI    (DIVA) Last location used by the current option.
! ILGREP (DIVAMC) Used when correction to keep track of equations that
!   are to use a certain error tolerance.
! ILGROR (DIVACR) Index of last equation in the current group of
!   equations grouped for selecting integration order.
! ILOW   (DIVA) First location used by the current option.
! INCOM  (DIVADE) Array equivalenced to LDT in the common block DIVASC.
!   Used to simplify saving information in the common block.
! INCOP  (DIVAOP) Array containing data giving the amount of space in
!   IOPT used for each of the options.
! INGS   Current index for G-stop being examined in DIVAG.
! INICAS (DIVADE) Used to track the initialization for a delay equation.
!   = 1  Very beginning.
!   = 2  Getting derivative at the very beginning.
!   = 3  Getting derivatives at points prior to the initial point.
!   = 4  Getting derivative at initial point after iteration is started.
! INTCHK (DIVA) Array passed to OPTCHK containing information on storage
!   allocation.  See comments in OPTCHK for details.
! INTEG  (DIVAIN) Number of integrations being done. (<0 for
!   differentiations and =0 for interpolation.)  Also used as counter
!   when computing integration coefficients.
!        (DIVAPR) Number of integrations being done.
! INTEGS (DIVAPR) = -1 for equations that are not stiff, 0 for those
!   that are stiff.
! INTEGZ (DIVAIN) min(INTEG, 0)
! INTERP (DIVAIN) added to the usual integration order to get the order
!   to be used when interpolating: 3-KQMAXI, if HI=0; 1, if
!   |HI| > |XI(1)| and HI * XI(1) < 0; 0, otherwise -- the usual case.
! IOP10  (DIVAMC) Number of times diagnostic output is to be given when
!   leaving DIVAcr (the corrector).
! IOP11  (DIVAMC) Gives current step number of the method.  Tells how
!   many of certain coefficients must be computed. (Has nothing to do
!   with options.) = min(max integ order + 1, KDIM).  Also set when
!   starting to flag that certain memory locations must be set to 0.
! IOP12  (DIVAMC) Points to location in F() where user supplied values
!   of HINC, HDEC, HMIN, and HMAX.  (0 if option 12 not used.)
! IOP13  (DIVAMC) If not zero, reverse communication will be used for
!   getting the values of derivatives.  Associated with option 13.
! IOP14  (DIVAMC) If not zero, reverse communication will be used in
!   place of calls to the output routine.  Associated with option 14.
! IOP15  (DIVAMC) If not zero, a return will be made to the user after
!   the initialization.  Associated with option 15.  This might be used
!   to overlay DIVA, some of the user's code, and perhaps DIVAop.
! IOP16  (DIVAMC) Points to location in KORD() where information for
!   specifying the error tolerance is specified.  See option 16.
! IOP17  (DIVAMC) Used in initialization for option 17, afterwards this
!   cell is used by KEXIT which is equivalenced to IOP17.
! IOP18  (DIVAMC) Points to location in KORD() where information for
!   specifying a grouping of equations for derivative evaluation is
!   stored.  See option 18.
! IOP19  (DIVAMC) Points to location in KORD() where information for
!   specifying a grouping of equations for integration order control
!   is stored.  See option 19.
! IOP20  (DIVAMC) Used for option 20, gives first location in F where
!   estimated errors are to be stored.  Expected to be useful in a
!   program for solving boundary value problems using multiple shooting.
! IOP21  (DIVAMC) Was used for stiff equations option (never completely
!   coded).  The optional code still uses this (don't activate it!).
!   Now used to flag the location if F where the user has stored the
!    tolerance to use in finding G-Stops.
! IOP21S (DIVAMC) Was used for stiff equations see above.
! IOP22  (DIVAMC) Set aside for possible option for stiff equations.
! IOP3   (DIVAMC) Value set by option 3.
!   =  0 Interpolate to final point. (The default)
!   =  1 Integrate to final point.
!   = -1 Extrapolate to final point.
! IOP4   (DIVAMC) Value set by option 4.  The output routine is called
!   with KORD(1) = 4, every IOP4 steps.  (Default value for IOP4 is a
!   very large number.
! IOP5   (DIVAMC) Value provided by option 5, used to specify extra
!   output points.
! IOP6   (DIVAMC) Value provided by option 6.  If nonzero, the output
!   routine is called at the end of every step.  If > 0, there are
!   IOP6 interpolating G-Stops.
! IOP7   (DIVAMC) Value provided by option 7.  If > 0, there are K7
!   extrapolating G-Stops.
! IOP8   (DIVAMC) Value provided by option 8.  If nonzero, the output
!   routine is called with KORD(1)=8 whenever the step size is changed.
! IOP9   (DIVAMC) Value provided by option 9.  Used to specify that the
!   user wishes to save the solution.
! IOPIVA (DIVA) Used to save length of IOPT vector for error messages.
! IOPST  (DIVASC) Intended for possible use in stiff equations.
! IOPT   (formal DIVA and IVAOP) Used to specify options.
! IOPTC  (DIVAOP) In DIVAOP equivalenced so that IOPTC(3) is equivalent
!   to IOP3.
! IOPTS  (DIVAOP) Array containing the current default values to be
!   stored into IOPTC.
! IORD   (DIVACR) Index of first equation in the current group of
!   equations grouped for selecting integration order.
! IOUTKO (DIVADC) Used in DIVADI to point to KORD to keep track of
!   equation grouping for diagnostic output.
! ISVCOM (DIVADE) Used to save info. in the common block DIVASC.
! ITERS  (DIVADE) Counts iterations in starting delay differential
!   equations.  Max. value for this is arbitrarily 100.
! ITOLEP (DIVAMC) Used for temporary storage, and for the index of a
!   tolerance relative to the start of tolerances.
! IVC1   (DIVADB) Array used for output of variables IOPST to NUMDT in
!   common block DIVASC.
! IVC2   (DIVADB) Array used for output of variables ICF to NY in
!   common block DIVAMC.
! IWB    (DIVADE) Current base index for saving F values in WDE when
!   starting delay differential equations.
! IY     (DIVAMC) Used for the current index to the Y() array.  (Local
!   variable in DIVAIN used in computing IYI.)  Equivalenced to
!   IZFLAG in DIVAG.
! IYI    (DIVAIN) Y(IYI) is currently being computed.
! IYN    (DIVAIN) Y(IYN) is base Y() corresponding to Y(IYI).
! IYNI   (DIVAIN) Used as base index for computing IYN as IY is for INI.
! IYO    (DIVADE) Points to first base value of Y for current
!   interpolation when getting values for a delay differential equation.
! IZFLAG (DIVAG)  Equivalenced to IY.  Set to 0 initially, and later
!   set to the value returned by *ZERO.
!    = 0  Value set on entry at start of search.
!    = 1  Compute next g again.
!    = 2  Normal terminiation.
!    = 3  Normal termination -- error criterion not satisfied.
!    = 4  Apparent discontinuity -- no zero found.
!    = 5  Couldn't find a sign change.
!    = 6  *ZERO was called with a bad value in IZFLAG.
! J      For temporary storage. (In DIVA,A,BU,CR,DA,DB,DE,HC,IN,OP,PR)
! J1     (DIVAA & DA) Used for temporary storage.
! J2     (DIVAA) Used for temporary storage.
! JL     (DIVA) Used for checking storage.
! JLGREP (DIVACR) Contents of first location of KORD (called LGROUP in
!   DIVACR) for the current error tolerance rule.
! JLGROR (DIVACR) Contents of first location of KORD for the current
!   integration order control.
! JLIM   (DIVA) Used for checking second item in KORD list for options
!   16 and 19.
! K      For temporary storage.  (In DIVA,A,BU,CR,DA,DB,DE,HC,IN,OP,PR)
! KDIM   Parameter giving the largest number of differences supported.
!        Used in all the routines.
! KEMAX  (DIVAMC) Index associated with equation giving the largest
!   value for (estimated error) / (requested error).
! KEXIT  (DIVAMC) Equivalenced to IOP17 which is not used after
!   initialization.  Defines actions when KORD2I = -7.  (Referenced in
!   (DIVAA,DA,G).)
!   =  1  Take the step over with reduced H.
!   =  2  Take the step over.
!   =  3  Do the end of step call to OUTPUT.
!   =  4  Reset TMARK, then do same as for KEXIT = 2.
!   =  5  Reset TMARK, then do same as for KEXIT = 3.
!   =  6  Give the fatal error diagnostic.
! KFERR  (DIVA)  Temporary storage in checking for option 16.
! KGO    (DIVA)  Used to tell from whence a check is being done or an
!   error message is being written.
!   = 1 Checking an equation group for variational equations.
!   = 2 Checking an equation group for diagnostic print.
!   = 3 Checking an equation group for integration order control.
!   = 4 Checking an equation group for error control.
!   = 5 Checking an equation group for specifying ODE orders.
!   = 6 Found a problem with output type for printing.
!   = 7 Found a problem with an output group for printing.
!   = 8 Found a problem with input NEQ.
!   = 9 Order specified for the ODE's in the system is out of range.
!   =10 Option 16 was not used (an error).
!   =11 Error tolerance of 0 specified without proper flags.
! KIS    (DIVAMC) Used to check if it is time to dump the solution.
!   The check involves incrementing KIS at the end of the step, and
!   dumping the solution if KIS is 0.
!   = -1  Set in DIVAcr when it is time to dump solution
!   =  0  When starting
!   =  2  After being dumped.
!   This is set to 1000 just after a user specified discontinuity, and
!   counted up from that point.
! KMARK  (DIVAMC) Identifies the type of output associated with the next
!   output point specified by TSPECS.
! KONV   (DIVADE) Counts iterations.  Test for convergence if KONV > 1.
! KORD   (formal in DIVA,A,BU,CR,DA,DB,DE,G,IN,PR) KORD(1) is used to
!   return flags for the user to test, and KORD(2) tells what routine
!   the flag is associated with.  See KORD1I and KORD2I below and the
!   write up for the program.  KORD(3) is used for communicating extra
!   information to the user in some cases.  KORD(4) to KORD(NTE+3) are
!   used for integration order for the equations, and the rest of KORD()
!   is available for user options.
! KORD1I (DIVAMC) Helps in defining the state of the integrator.
!   Frequently has the same value as KORD(1).  Meaning depends on the
!   value of KORD(2), or the value about to be assigned to KORD(2).
!   <  0  Happens when preparing to give output with extrapolation.
!   =  0  Happens when checking F at points for noise test.
!   =  1  (KORD(2)=-1)  End of integration has been reached.
!   =  1  (KORD(2)= 0)  Computing first predicted derivative.
!   =  1  (KORD(2)= 1)  Output for initial point.
!   =  2  (KORD(2)=-1)  Giving diagnostic for noise limiting precision.
!   =  2  (KORD(2)= 0)  Computing corrected derivative.
!   =  2  (KORD(2)= 1)  Output for TSPECS(3).
!   =  3  (KORD(2)=-1)  Diagnostic for step size reduction too fast.
!   =  3  (KORD(2)= 0)  Computing variational derivative.
!   =  3  (KORD(2)= 1)  Output for TSPECS(4).
!   =  4  (KORD(2)=-1)  Error, discontinuity.
!   =  4  (KORD(2)= 1)  Output for certain number of steps.
!   =  5  (KORD(2)= 0)  Get initial derivatives for stiff equations.
!   =  5  (KORD(2)= 1)  Extra output from TSPECS.
!   =  6  (KORD(2)= 1)  End of step output.
!   =  7  (KORD(2)= 0)  Evaluate G before extrapolated output point.
!   =  7  (KORD(2)= 1)  Evaluate G before extrapolated output point.
!                       (Also used when checking for other G's after
!                        finding one.)
!   =  8  (KORD(2)= 1)  Tell user step size has changed.
!   =  9  (KORD(2)= 1)  Request for user to save solution.
!   = 11  (KORD(2)=-1)  Error, step size too small at end of start.
!   = 12  (KORD(2)=-1)  Error, step size is too small.
!   = 13  (KORD(2)=-1)  Error, output points specified badly.
!   = 21  (KORD(2)=-1)  H too small to give reasonable change when added
!                       to T.
!   = 22  (KORD(2)=-1)  Error, bad tolerance.
!   = 23  (KORD(2)=-1)  Set after message for a fatal error.
!   = 24  Set on error message in DIVA, along with KORD2I = -4.
!   Also used as an index into MLOC in DIVAA when an error is being
!   processsed, see MLOC below.
! KORD2I (DIVAMC) Helps in defining the state of the integrator.
!   Frequently has the same value as KORD(2).
!   = -3  Set in DIVAg, to get a derivative evaluation.
!   = -2  Set in DIVAg, to get another entry to OUTPUT.
!   = -1  Return to calling program, done, interrupt, or got an error.
!   =  1  Calling OUTPUT or returning to user for OUTPUT type action.
!   =  0  Calling DERIVS or returning to user for DERIVS type action.
!   = -4  Error message in DIVA and in DIVAop, along with KORD1I = 24.
!   = -5  Starting
!   = -6  Starting, getting the initial derivative value or derivatives
!         for the noise test.
!   = -7  Done some extrapolation, KEXIT defines the action to take.
!         Set in DIVAg to activate KEXIT action in DIVA.
!   = -8  Set when user has requested adjustment of the difference
!         tables for a discontinutiy.
! KORDI  (DIVASC) Order of differential equation being integrated.  If
!   all orders are the same, this set once at the beginning.
! KOUNT   (DIVADE) Count of number of points back from the initial point
!   when solving a delay differential equation.
! KOUNTM  (DIVADE) Largest value currrently allowed for KOUNT.
! KOUNTX  (DIVADE) Largest value allowed for KOUNTM.
! KOUTKO  Used in DIVACR to track where output is wanted.
! KPRED  (DIVAMC) Value assigned to KORD1I when getting a predicted
!   derivative.  (1 used now, 5 planned for use with stiff equations.)
! KQD    (DIVACR) = max(2, integration order)
! KQDCON (DIVAMC) Number of coefficients computed with constant step
!   size for stiff equations.
! KQICON (DIVAMC) Number of coefficients computed with constant step
!   size for nonstiff equations.
! KQL    (DIVACR) Integration order at start of (DIVACR)
! KQLORD (DIVACR) Saved value of KQL when equations are grouped for
!   controlling the integration order.
! KQMAXD (DIVASC) Maximum integration order used for stiff equations.
! KQMAXI (DIVASC) Maximum integration order used for nonstiff equations.
! KQMAXS (DIVAMC) Maximum integration order for equations that have
!   some limit on the error that can be committed.
! KQMXDS (DIVAMC) Used to save KQMAXD in case step is repeated and the
!   solution must be dumped.
! KQMXI  (DIVAIN) Maximum integration order used for integration or
!   interpolation, = KQMAXI+INTERP-1.
! KQMXS  (DIVAIN) Maximum step number, = max(KQMXI, KQMAXD).
! KQMXIL (DIVAMC) Value of KQMAXI the last time integration coefficients
!   were computed.
! KQMXIP (DIVAMC) = KQMAXI + MAXINT, for computing integration coeffs.
! KQMXIS (DIVAMC) Used to save KQMAXI in case step is repeated and the
!   solution must be dumped.
! KQN    (DIVACR) Value of integration order at end of DIVACR.
! KQQ    Used for the integration order for current equation.  (Values
!   < 0 are intended for stiff equations.)  (In DIVA,BU,DA,IN,PR)
! KSC    (DIVAMC) Number of steps that have been taken with a constant
!   step size.
! KSOUT  (DIVAMC) When KSTEP reaches this value, the output routine is
!   called with KORD(1) = 4.  The default value is a very large number.
! KSSTRT (DIVAMC) Set when ending one derivative per step to KSTEP + 2.
!   Checked later in DIVAHC to decide whether to set the step changing
!   factors to their nominal values.
! KSTEP  (DIVAMC) Number of steps taken since the start of integration.
! L      Used for temporary storage.  In DIVAIN, L is the initial value
!   of LDT, except L=1 if LDT=-1, and MAXINT >= 0.  (Used in DIVAA,BU
!   CR,DA,DB,IN,PR.)
! LAHAG  (DIVADB) Used to get proper offset into an diagnostic message.
! LAIAG  (DIVADB) Used to get proper offset into an diagnostic message.
! LDIS   (DIVAA) Count of steps since user flagged a discontinuity.
! LDT    (DIVASC) Used to keep track of state of difference table.
!   = -5  Used only on first step to indicate that an extra iteration
!         is desired to get a firm estimate on the error.
!   = -4  Set on initialization before there is any difference table.
!   = -3  Set just after predicting, interpolation is not allowed when
!         this value is set.
!   = -2  Set when difference table is to be updated to the end of the
!         current step, but no interpolation is to be done.  (For
!         dumping the solution.)
!   =  0  Calculations for current step are complete, it is not o.k. to
!         update the difference table.
!   =  1  Difference table has been updated to the end of the current
!         step, e.g. by doing an interpolation.
!   =  2  Set when doing a special interpolation during computation of
!         derivatives.  (For delay equations.)
! LEX    (DIVAMC) Indicates how to get values at next output point:
!   = -1  Extrapolate
!   =  0  Interpolate (The usual case.)
!   =  1  Integrate to the output point, integration is not continued.
! LGO    (DIVAIN) Used as an an assigned go to.  Result is to add in
!   extra correction term when LDT has been set to 2.
! LGROUP (formal) This is a part of KORD passed into DIVACR.  The first
!   location is the start of the information on the grouping of
!   equations for error control.
! LINC   (DIVAMC) Used to indicate state of step size selection.
!   = -10 After computed derivatives at base time, after computing other
!         extra derivatives for the noise test.
!   = -9  After computed second extra derivative for noise test.
!   = -8  After computed first extra derivative for noise test.
!   = -7  Dumping the solution and then doing a user initiated restart,
!         or getting ready to compute extra derivatives for the noise
!         test.
!   = -6  Dumping the solution before a restart.
!   = -5  Set on the first step, and also set when dumping the solution
!         after a discontinuity.
!   = -4  Repeat step with no change in the step size.
!   = -3  Set when the error tolerance is set improperly.
!   = -2  User has complete control of selecting the step size.
!   = -1  Step is being repeated.
!   =  0  Step size is not to be increased on this step.
!   = k>0 Step size can be increased by HINCC**k.
! LINCD  (DIVAMC) Value of smallest k for which HINCC**k >= 2.
!   (=-2 if user is specifying all step size changes.)
! LINCQ  (DIVAMC) Value of smallest k for which HINCC**k >= 4.
! LIOPT  (DIVAOP) Value of the last index in IOPT on the last call.
!   Used so DIVA can print IOPT in error messages.
! LL     (DIVACR) Temporary variable used when equations are grouped
!   for integration order control.
! LNOTM1 (DIVAIN) Logical variable = L /= -1.  If LNOTM1 is true,
!   storage in Y() is different in some way lost to antiquity.  Such
!   a case can only arise in the case of stiff equations.
! LOCF1  (DIVADB) Gives packed data needed for output of tables by the
!   message processor MESS.  See comments there under METABL for defs.
! LOCF2  (DIVADB) As for LOCF1 above.
! LOCM   (DIVAA) Parameter = 32*256, used to unpack integers stored
!   in MLOC for use in error message processing.
! LPRINT (formal, DIVADB) Defines how much printing is to be done in
!   DIVADB.  Let |LPRINT| = 10*N1 + N2     (N1,N2 digits)
!    N1=1   Do not print any variables external to the integrator.
!    N1=2   Print  tspecs, current y, past y, current f, all pertinent
!           contents of KORD, and TOL.
!    N1=3   Above + difference tables up to highest difference used.
!    N1=4   Same as N1=1 + all in storage allocated for differences.
!    N2=1   Do not print any variables internal to the integrator.
!    N2=2   Print all scalar variables in interpolation common block.
!    N2=3   Above + all scalar variables in main integ. common block.
!    N2=4   Same as N1=3 + all used in arrays XI,BETA,ALPHA, first
!           column of G, GS,RBQ,SIGMA
!    N2=5   Same as N1=4 + all used in arrays G,D,DS,V
! LSC    (DIVAMC) Indicates if starting or if noise may be present.
!   =k<0 -k steps have been taken for which noise appears to be limiting
!        the precision.
!   = 0  Usual case
!   = 1  Doing 1 derivative per step after initial part of start.
!   = 2  Used as flag that it is time to set LSC=0.
!   = 3  Third step, hold the order constant.
!   = 4  Second step, increase orders from 2 to 3.
!   = 5  First step, third time through the first step (if required).
!   = 6  First step, second time through.
!   = 7  First step, first time through.
!   = 8  Set on initialization.
! LTXT?? Names of this form are used in setting up data statements for
!   error messages.  These names are generated automatically by PMESS,
!   the program that makes up these messages.
! LX     (DIVAA) Used for temporary storage in computing TMARKA().
!        ( formal DIVADE)  An integer array containing extra
!   information, as follows.
!  LX(1) Points to a location in Y beyond those already in use.  Values
!        of Y requested are computed at TSPECS(1) - Y(LX(1)) and stored
!        starting at Y(LX(1)+1).  If this index is 0, no more extra Y
!        values are to be computed.
!  LX(2) Index of the first equation for which the Y's above are to be
!        computed.  Y(LX(1)+1) will correspond to this first equation
!        index.
!  LX(3) Index of the last equation for which the Y's above are to be
!        computed.  Thus the Y's stored starting at Y(LX(1)+1) will
!        require no more space than half the space ordinarily required
!        for the array Y(), and may require significantly less.
!  LX(4) Maximum number of times to integrate F to get Y.  This should
!        be > 0, and less than or equal to the order of the highest
!        order differential equation.  (= 0 is allowed, but probably
!        not what you want.  It would give a value only for F.)  Space
!        must be set aside for all integrals of F, even if not all are
!        requested.  For a first order system, all Y's are just the
!        first integrals of the corresponding F's.  For higher order
!        equations, the first Y associated with a given F is the d-th
!        integral of the corresponding F, where d is the order of the
!        equation, and the last Y corresponding to the F is the first
!        integral of that F.
!  LX(5) As for LX(4), but gives the index for the fewest number of
!        times to integrate F.  Ordinarily this should be > 0.  If 0 is
!        requested, an estimate for the value of F at the delay point is
!        computed.  This should not be 0 more than once, for equations
!        covering the same index, since later such requests would write
!        over the earlier results.
!  LX(5i+k) , k = 1, 2, ... 5.  Treated as for the cases above.  If i
!        different cases of delayed Y's are to be computed, then
!        LX(5i+1) must be 0.
! LX2    (DIVADE) Value of LX(5i+2), when working on the i-th delay.
! MACT   Used in the programs which call the error message program.
!   This array difines the actions to be taken by that program.  (In
!   (DIVA,A,DA,DE,G,IN,OP)
! MACT0  (DIVADB) Used to call the message program, see MACT.
! MACT?  As for MACT, in (DIVA,CR,DB)
! MACTFV (DIVADB) As for MACT0.
! MAXDIF (DIVASC) Maximum differentiations required for stiff equations.
! MAXINT (DIVASC) Maximum integrations required.  (= max. order of
!   differential equations if equations are not stiff.)
! MAXKQ  (DIVA, BU)e
! MAXKQD (DIVAMC) Largest integration order allowed for stiff equations.
! MAXKQI (DIVAMC) Largest integ. order allowed for nonstiff equations.
! ME???? Parameters defining constants used for interaction with the
!   error message program MESS.  See comments there for definitions.
!   (In DIVA,A,DA,DE,G,IN,OP)
! METHOD (DIVAMC) Defines kind of methods being used.
!   = -1  Only stiff equations are being integrated.
!   =  0  Only nonstiff equations are being integrated.
!   =  1  Both kinds of methods are required.
! MLOC   (DIVA,A,DE) Contains locations in MTEXT for error messages.  In
!   DIVAA this data is packed using MLOC??, see below.
! MLOC?? (DIVAA) Parameters constructed to aid in making up packed data
!   for processing error messages.  Low two digits give the value of
!   KORD1I to use for the error index and later processing, the next two
!   give the error severity level, and the rest point to text used for
!   the message.
! MODF2  (DIVADB) Used in constructing the same kind of packed data as
!   described for LOCF1 above.
! MULTJ  Local to DIVAOP for calls not using F.
! MTEXT  (DIVA,A,CR,IN,OP) Text for error messages.
! MTXT?? (DIVA,A,CR,DA,DB,DE,G,IN,OP) Equivalenced into MTEXT.
! N      Used for temporary storage.  (In DIVAHC,IN,PR)
! NDTF   (DIVASC) Location in F() where difference table starts.
! NE     (DIVAMC) Number of equations in the first group.  (=NTE if
!   option 18 is not used.)
! NEDDIG (DIVADB) Parameter = -MEDDIG.
! NEPTOL (DIVAMC) Used for temporary storage and to save the value of
!   ITOLEP for error messages.
! NEQ    (formal) Total number of equations being integrated.
! NG     (DIVAMC) Used in DIVAg for the number of g's in the current
!   context.
! NGSTOP (DIVAG) Dimension 2 array equivalenced to IOP6, and IOP7.  To
!   get the number of interpolating and extrapolating G-Stops.
! NGTOT  (DIVAMC) NGTOT(1) gives the number of interpolating G-Stops,
!   and NGTOT(2) gives the number of extrapolating G-Stops.
! NKDKO  (DIVASC) If this is nonzero (option 17), it gives the location
!   in KORD() where a vector defining the order of each equation is
!   specified.
! NLX    (DIVADE) Temporary index used to keep track of interpolations
!   being done to get Y() values for a delay differential equation.
! NOISEQ (DIVAMC) max(2, order of equation for which (error estimate)/
!   (error requested) is a maximum).
! NOUTKO (DIVAMC) If nonzero, gives the index in KORD where information
!   on what equations are to be included in the diagnostic output is
!   given.   See option 10.
! NSTOP  (formal) In DIVAG.  Index of the G-stop, see IFLAG.
! NTE    (DIVASC) Total number of equations being integrated = NEQ.
! NTEXT  (formao DIVADB) Character variable containing heading text.
! NTOLF  (DIVAMC) First location in F() where tolerance specifying
!   accuracy desired is stored.
! NUMDT  (DIVASC) Maximum allowed number of differences available for
!   doing an integration.
! NXTCHK (DIVA) Equivalenced to INTCHK(1), which gives the next
!   available location in INTCHK for storing data on storage allocation.
! NY     (DIVAMC) Total order of the system.
! NYNY   (DIVASC) Location in Y() where the base value for Y() is saved.
! NYNYO  (DIVADE) Equivalenced to the saved value from common of NYNY.
! OUTPUT (formal) Name of subroutine to be called for the output of
!   data or for computing G-Stops.  Not used if option 14 is set.
! OVD10  (DIVAEV) (largest floating point number) / 10.
! OVTM75 (DIVAEV) (largest floating point number) ** (-.75)
! RBQ    (DIVAMC) Array containing data for the preliminary noise test.
! RD     (formal DIVACO) Array use to contain floating point data from
!   common.  Values are returned in locations 1 to 3 as follows.
!   1    EMAX =  Max. ratio of estimated error to requested error
!   2            Reserved for future use
!   3            Reserved for future use
! REF    (DIVACR) Array of length 3 used for translating error tolerance
!   type into the factor used for exponential averaging for that type.
! RND    (DIVACR) Usually the current estimated error.  Used in deciding
!   if noise is limiting precision.
! RNOISE (DIVACR) Value used in comparison with RBQ() for preliminary
!   noise test.
! ROBND  (DIVAMC) Used to influence the selection of integration order.
!   The larger ROBND, the harder it is to increase the order and the
!   easier it is to decrease it.
! RVC2   (DIVADB) Array used for output of variables DNOISE to SNOISE in
!   common block DIVAMC.  These are variables that don't require a great
!   deal of precision.
! S      (DIVACR) Estimate of (step size) * eigenvalue of Jacobian.
! SIGMA  (DIVAMC) The k-th entry of this array contains a factor that
!   gives the amount the k-th difference is expected to increase if the
!   step size in increased.  These numbers get bigger it there is a past
!   history of increasing the step size.
! SIGMAS (DIVAA) Saved value of SIGMA(k) from the last step, where k =
!   integration order for equation with index KEMAX.
! SNOISE (DIVAMC) Value used in comparison with RBQ() on equation with
!   largest value for (error estimate) / (error requested).
! T      (formal) in DIVAIN. T(1) contains the point to be interpolated
!   to, and T(2) is used in a check that |HI| <= |T(2)|.  When used by
!   other routines in this package, TSPECS is passed in for T.
! TB      (DIVADE) Base time for current interpolation.
! TC      (DIVADE) Original value of TN when getting past Y's for a
!   delay differential equation.
! TEMP   Used for temporary storage, in DIVAHC,PR
! TEMPA  (DIVACR) Array equivalenced to (TPS1,TPS2,TPS3,TPS4).
! TEMPAO (DIVACR) Array used to accumulate values in TEMPA.
! TG     (DIVAMC) TG(1) gives the last value of TSPECS(1) for which an
!   interpolatory G-Stop has been computed.  TG(2) is defined similarly
!   for extrapolatory G-Stops.
! TGSTOP (DIVAMC) TGSTOP(1) gives the value of TSPECS(1) where the last
!   0 for an interpolatory G-Stop was found.  TGSTOP(2) is defined
!   similarly for extrapolatory G-Stops.
! TMARK  (DIVAMC) Location of the next output point.
! TMARKA (DIVAA)  Array of length 2 equivalenced to TMARK (and TMARKX).
! TMARKX (DIVAMC) Location of the next output point to be found using
!   integration or extrapolation.  This variable must follow immediately
!   after TMARK in the common block.
! TN     (DIVASC) The value of TSPECS(1) at the conclusion of the last
!   step.
! TNEQ   (DIVADB) Array of dimension 1 equivalenced to TN so that an
!   array can be passed to *MESS.
! TOL    (formal) This is a part of F passed into DIVACR.  The first
!   location is the start of the information on the tolerances for error
!   control.
! TOLD   (DIVAG) Value of TSPECS(1) on one side of a zero.
! TOLG   (DIVAMC) Tolerance to pass to dzero when locating G-Stops.
! TOUT   (DIVAMC) Location of next output point defined by value of
!   TSPECS(3).  Such output is given with KORD(1) = 2.
! TP     (DIVA,A,DA,DE,HC) Used for temporary storage.
! TP1    (DIVAA,DA,HC,IN,PR) Used for temporary storage.
! TP2    (DIVAA,DA,HC,PR) Used for temporary storage.
! TP3    (DIVAA) Used for temporary storage.
! TPD    (DIVABU) Used for temporary storage.
! TPP    (DIVACR) Used for temporary storage.  Usually same as TPS3.
! TPS1   (DIVAA,CR) Used for temporary storage.  (In DIVACR is the
!   difference of order KQQ-2)
! TPS2   (DIVAA,CR) Used for temporary storage.  (In DIVACR is the
!   difference of order KQQ-1)
! TPS3   (DIVACR) Contains the difference of order KQQ.  This is the
!   last difference used in the corrector.
! TPS4   (DIVACR) Contains the difference of order KQQ+1.
! TPS5   (DIVACR) Temporary storage.
! TPS6   (DIVACR) Temporary storage.
! TPS7   (DIVACR) Temporary storage.
! TSAVE  (DIVAG) Value of TSPECS(1) before starting the search for a 0.
! TSPECS (formal DIVA,A,DB,DE,G)
!   TSPECS(1) is the current value of the independent variable.
!   TSPECS(2) is the current value of the step size.
!   TSPECS(3) is the increment to use between output points that give
!             output with KORD(1) = 2.
!   TSPECS(4) is the "final" output point.
! V      (DIVAMC) Array used in computing integration coefficients.
! XI     (DIVASC) XI(K) = TSPECS(1) - value of TSPECS(1) K steps
!   previous.
! W      (DIVAHC) Array used in computing integration coefficients.
! WDE    (formal, DIVADE)  Array used for working storage.  This storage
!   is used to save derivative values when iterating to get started.  To
!   be safe one should allow as much space as is allowed for differences
!   in F.  In most cases the start will not require this much space
!   however.  This array is also intended for the support of saving long
!   past histories.
! Y      (formal, DIVA,A,CR,DA,DB,DE,G,IN,PR) Array containing the
!   independent variable and all derivatives up to order one less than
!   the order of the differential equation.  Also use to save these
!   values at the beginning of the current step, the base values.
! YN     (formal, in DIVAPR)  Base values of y, these follow the
!   current values of the dependent variable, y, in Y().


    recursive subroutine DIVA(me, TSPECS, Y, F, KORD, NEQ, DIVAF, DIVAO, IDIMT,     &
                    IDIMY, IDIMF, IDIMK, IOPT)

      class(diva_class), intent(inout) :: me

      integer NEQ, IDIMT, IDIMY, IDIMF, IDIMK
      integer KORD(*), IOPT(*)
      real(wp) TSPECS(*), Y(*)
      real(wp) F(*)
      procedure(diva_func) :: DIVAF, DIVAO

      integer KGO, INTCHK(0:30), NXTCHK
      integer IHI, JL, J, ILOW, K, KQQ, JLIM, KFERR
      integer IOPIVA(2)
!
      equivalence (INTCHK(1), NXTCHK)

      real(wp), parameter :: CM1 = -1.0_wp

!
!                      Declarations for error message processing.
!
      character TEXT1(1)*10

      integer, parameter :: MENTXT = 23
      integer, parameter :: MEIDAT = 24
      integer, parameter :: MEMDA1 = 27
      integer, parameter :: MECONT = 50
      integer, parameter :: MERET  = 51
      integer, parameter :: MEEMES = 52
      integer, parameter :: METEXT = 53
      integer, parameter :: MEIVEC = 57
!
      integer MACT(16), MLOC(12), MACT1(4)
!
! ********* Error message text ***************
![Last 2 letters of Param. name]  [Text generating message.]
!AA DIVA$B
!AB The interval [1, 10**6], bounds the allowed values for NTE=$I.$E
!AC For option $I, the interval [$I, $I], bounds the allowed $C
!   values for the integration order which is set to $I.$E
!AD Option 16 must be used for error control.$E
!AE F($I) = $F, but it must be -1.0 when skipping the error check.$E
!AF For option $I, the interval [$I, $I] bounds the allowed $C
!   values for KORD($I)=$I, which is used to specify an $B
!AG output type for printing.$E
!AH output group for printing.$E
!AI equation group for variational equations.$E
!AJ order for a differential equation.$E
!AK equation group for diagnostic print.$E
!AL equation group for integration order control.$E
!AM equation group for error control.$E
!AN Option 5 argument must be <= 0 or > 4.$E
!   $
!AO KORD values for this option starting at KORD($M) are:$E

     integer, parameter :: LTXTAA =   1
     integer, parameter :: LTXTAB =   7
     integer, parameter :: LTXTAC =  71
     integer, parameter :: LTXTAD = 183
     integer, parameter :: LTXTAE = 226
     integer, parameter :: LTXTAF = 290
     integer, parameter :: LTXTAG = 400
     integer, parameter :: LTXTAH = 427
     integer, parameter :: LTXTAI = 455
     integer, parameter :: LTXTAJ = 498
     integer, parameter :: LTXTAK = 535
     integer, parameter :: LTXTAL = 573
     integer, parameter :: LTXTAM = 620
     integer, parameter :: LTXTAN = 655
     integer, parameter :: LTXTAO =   1

      character MTXTAA(3) * (233)
      character MTXTAB(1) * (55)
      data MTXTAA/'DIVA$BThe interval [1, 10**6], bounds the allowed val&
     &ues for NTE=$I.$EFor option $I, the interval [$I, $I], bounds the$&
     & allowed values for the integration order which is set to $I.$EOpt&
     &ion 16 must be used for error control.$EF($I) = ','$F, but it must&
     & be -1.0 when skipping the error check.$EFor option $I, the interv&
     &al [$I, $I] bounds the allowed values for KORD($I)=$I, which is us&
     &ed to specify an $Boutput type for printing.$Eoutput group for pri&
     &nting.$Eequation gro','up for variational equations.$Eorder for a$&
     & differential equation.$Eequation group for diagnostic print.$Eequ&
     &ation group for integration order control.$Eequation group for err&
     &or control.$EOption 5 argument must be <= 0 or > 4.$E'/
      data MTXTAB/'KORD values for this option starting at KORD($M) are:&
     &$E'/

! End of automatically generated error message code.
!
!        for KGO =     1      2      3      4      5      6      7
      data MLOC / LTXTAI,LTXTAK,LTXTAL,LTXTAM,LTXTAJ,LTXTAG,LTXTAH,     &
     &            LTXTAB,LTXTAC,LTXTAD,LTXTAE, LTXTAN /
!           KGO        8      9     10     11      12
!
!                      1  2  3 4       5  6       7       8       9 10
      integer, parameter :: MACT_0(*) = [MEEMES, 38, 24, 0, MENTXT, 0, METEXT, MECONT, MEMDA1, &
          0, METEXT, MEIDAT, 0, MEIVEC, 0, MECONT]
!           11      12 13     14 15     16
      integer, parameter :: MACT1_0(*) = [METEXT, MEIVEC, 0, MERET]
      data TEXT1 / 'IOPT()= $B' /
!
! ************** START OF EXECUTABLE CODE ******************
!
!     **** TEST IF CONTINUING AN INTEGRATION
      ! message action templates (set on each call: no saved state)
      MACT = MACT_0
      MACT1 = MACT1_0
      if (KORD(1) /= 0) go to 330
!     **** INITIALIZE VARIOUS SCALARS
      me%kstep = 0
      me%kqmxis = 0
      me%usrret = .false.
      me%kord2i = -5
      KORD(2) = -1
      me%nte = NEQ
      me%ne = me%nte
      me%tolg = 0.0_wp
!     **** SET UP OPTIONS
      if (IOPT(1) /= 0) call DIVAOP(me, IOPT, F)
      IOPIVA = [1111, 0]
      call DIVAOP(me, IOPIVA, F)
      if (IOPT(1) == 0) IOPIVA(2) = 1
!
      if ((me%ne <= 0) .or. (me%ne > 1000000)) then
         me%idat(1) = me%ne
         KGO = 8
         go to 650
      end if
!                         Set up diagnostic print on storage allocation.
      INTCHK(0) = 245
      if (me%iop(10) /= 0) INTCHK(0) = 247
!
!     **** CHECK TSPECS STORAGE ALLOCATION
      INTCHK(2) = IDIMT
      INTCHK(3) = 4
      NXTCHK = 4
      if (me%iop(5) /= 0) then
         INTCHK(4) = 5
         INTCHK(5) = 5
         if (me%iop(5) > 0) then
            INTCHK(6) = me%iop(5) - 4
            if (me%iop(5) < 5) then
               KGO = 12
               go to 600
            end if
         else
            IHI = -me%iop(5)
            JL = 4
            do 15 IHI = IHI, IDIMK-3, 3
               J = abs(KORD(IHI))
               if (J == 0) go to 20
               if (abs(KORD(IHI + 2)) > 1) then
                  me%idat(2) = -1
                  me%idat(3) = 1
                  KGO = 6
                  go to 600
               end if
               if ((J <= JL) .or. (J > KORD(IHI+1))) then
                  KGO = 7
                  me%idat(2) = JL + 1
                  me%idat(3) = KORD(IHI+1)
                  go to 610
               end if
               JL = KORD(IHI+1)
   15       continue
            if (KORD(IHI) /= 0) IHI = IHI + 3
   20       INTCHK(6) = JL - 4
         end if
         NXTCHK = 7
      end if
   25 call OPTCHK(INTCHK, IOPT, 'DIVA / TSPECS$E')
      if (NXTCHK < 0) me%kord2i = -4
!
!     **** CHECK KORD STORAGE ALLOCATION
      INTCHK(2) = IDIMK
      INTCHK(3) = me%ne + 3
      NXTCHK = 4
      if (me%iop(5) < 0) then
         INTCHK(4) = 5
         INTCHK(5) = -me%iop(5)
         INTCHK(6) = IHI + me%iop(5)
         NXTCHK = 7
      end if
!
!++  Code for VAREQ is active
      if (me%iop(18) /= 0) then
         me%ne = abs(KORD(me%iop(18)))
         INTCHK(NXTCHK) = 18
         ILOW = me%iop(18)
         KGO = 1
!.       **** CHECK OPTION FOR VALID INPUT
         go to 430
      end if
!++  End
   30 continue
      if (me%nkdko /= 0) then
!                        **** STORAGE ALLOCATED FOR ODE ORDERS
         INTCHK(NXTCHK) = 17
         INTCHK(NXTCHK+1) = me%nkdko
         INTCHK(NXTCHK+2) = me%nte
         NXTCHK = NXTCHK + 3
      end if
! **** SET INITIAL INTEGRATION ORDERS, TEST ODE ORDERS ****
!
      me%maxint = 0
      me%maxdif = 0
      me%ny = 0
      do 80 K = 1, me%nte
         if (me%nkdko /= 0) me%kordi = KORD(me%nkdko + K - 1)
         me%ny = me%ny + abs(me%kordi)

!     **** EQUATION IS TO USE AN EXPLICIT METHOD
   60    KQQ = 1
         me%maxint = max(me%maxint, me%kordi)
   70    if ((me%kordi > MAXORD) .or. (me%kordi <= 0)) then
!                    Set up error message.  KORDI is out of range.
            me%idat(1) = 17
            me%idat(2) = 1
            me%idat(3) = MAXORD
            if (me%nkdko /= 0) then
               KGO = 5
               ILOW = me%nkdko
               IHI = me%nkdko + K - 1
               go to 640
            else
               KGO = 9
               me%idat(4) = me%kordi
               go to 650
            end if
         end if
         KORD(K + 3) = KQQ
   80 continue
!     **** SET FLAGS WHICH DEPEND ON METHOD USED
   90 me%method = 0
      me%kpred = 1
  100 continue
!
! ******* CHECK KORD FOR DIAGNOSTIC OUTPUT CONTROL *********
!
!++  Code for OUTPUT is active
      if (me%iop(10) > 0) then
         if (me%noutko /= 0) then
            INTCHK(NXTCHK) = 10
            ILOW = me%noutko
!.    **** Check option for valid input
            KGO = 2
            go to 430
         end if
      end if
!++  End
  110 continue
!
! ********** CHECK KORD FOR INTEGRATION ORDER CONTROL ******
!
!++  Code for INTEGO is active
      if (me%iop(19) /= 0) then
!.           **** Check option for valid input
         INTCHK(NXTCHK) = 19
         ILOW = me%iop(19)
         JLIM = -30
         KGO = 3
         go to 430
      end if
!++  End
  120 continue
!
! ********** CHECK SET UP FOR ERROR TOLERANCES *************
!
      INTCHK(NXTCHK) = 16
      ILOW = me%iop(16)
      JLIM = -5
      KGO = 4
      if (me%iop(16) /= 0) go to 430
!.                      **** IN CURRENT CODE, IOP16=0 IS AN ERROR
      KGO = 10
      go to 650
  150 continue
!     **** CHECK KORD STORAGE ALLOCATION
      call OPTCHK(INTCHK, IOPT, 'DIVA / KORD$E')
      if (NXTCHK < 0) me%kord2i = -4
!
!     ******** DONE CHECKING KORD STORAGE ALLOCATION *******
!
!     **** CHECK  Y  STORAGE ALLOCATION
      INTCHK(2) = IDIMY
      INTCHK(3) = me%ny + me%ny
      NXTCHK = 4
      me%nyny = me%ny + 1
      call OPTCHK(INTCHK, IOPT, 'DIVA / Y$E')
      if (NXTCHK < 0) me%kord2i = -4
!
!     **** CHECK  F  STORAGE ALLOCATION
      INTCHK(2) = IDIMF
      INTCHK(3) = me%nte
      NXTCHK = 4
      if (me%iop(16) /= 0) then
!                                Error tolerance info.
         INTCHK(4) = 16
         INTCHK(5) = me%ntolf
         INTCHK(6) = IHI - me%iop(16) + 1
         NXTCHK = 7
      end if
      if (me%iop(12) > 0) then
         INTCHK(NXTCHK) = 12
         INTCHK(NXTCHK+1) = me%iop(12)
         INTCHK(NXTCHK+2) = 4
         NXTCHK = NXTCHK + 3
      end if
      if (me%iop(21) > 0) then
         INTCHK(NXTCHK) = 21
         INTCHK(NXTCHK+1) = me%iop(21)
         INTCHK(NXTCHK+2) = 1
         NXTCHK = NXTCHK + 3
      end if
      ! Set aside space for the difference tables.
      INTCHK(NXTCHK) = 0
      INTCHK(NXTCHK+1) = -KDIM * me%nte
      INTCHK(NXTCHK+2) = 0
      NXTCHK = NXTCHK + 3
      INTCHK(NXTCHK) = -5 * me%nte
      call OPTCHK(INTCHK, IOPT, 'DIVA / F$E')
      if (NXTCHK < 0) then
         me%kord2i = -4
      else if (me%kord2i /= -4) then
         do 290 K = NXTCHK+1, INTCHK(NXTCHK)
            if (INTCHK(INTCHK(K)) == 0) then
               me%ndtf = INTCHK(INTCHK(K)+1)
               me%numdt = min(KDIM, (INTCHK(INTCHK(K)+2)-me%ndtf+1) / me%nte)
               me%maxkqi = me%numdt - 1
            else
!         Take a quick return if needed space was not specified by user.
               me%kord2i = -4
            end if
  290    continue
      end if
      if (me%iop(9) + abs(me%iop(10)) + me%iop(11) /= 0) then
! Insure user doesn't get in trouble with F not iniitalized.
         do 300 K = me%ndtf, me%ndtf + me%nte*me%numdt - 1
            F(K) = 0.0_wp
  300    continue
      end if
  320 continue
      if ((me%kord2i == -4) .or. (me%iop(10) /= 0)) then
         MACT1(3) = IOPIVA(2)
         call MESS(MACT1, TEXT1, IOPT)
         me%kord1i = 24
         KORD(1) = 24
      end if
      me%tmarka(1) = TSPECS(1)
      me%tmarka(2) = TSPECS(4) + TSPECS(2)
!
!     **** DONE WITH INITIALIZATION AND CHECKING INPUTS
      if (me%iop(13) + me%iop(14) + me%iop(15) /= 0) return
  330 call DIVAA(me, TSPECS, Y, F, KORD, DIVAF, DIVAO)
      return
!
! ************ LOOP TO CHECK OPTION SPECIFICATIONS *********
!
  430 JL = 0
      do 560 IHI = ILOW, IDIMK
         J = KORD(IHI)
         go to (460, 480, 490, 490), KGO
!     **** CHECK ON VARIATIONAL EQUATIONS
  460    continue
!++  Code for VAREQ is active
         if (J == me%nte) go to 565
         if (J > me%nte) go to 620
  470    if (J == 0) go to 560
         if (J <= JL) go to 620
!++  End
!     **** Check on diagnostic output option
  480    continue
!++  Code for OUTPUT is active
!.    **** CHECK IF DONE
         if (J >= me%nte) go to 565
         if (J <= JL) go to 620
         go to 550
!++  End
  490    continue
!     **** Check integration order control (KGO=3) and
!     **** error tolerance equation grouping (KGO=4).
         if (J == me%nte) go to 565
         if (J > me%nte) go to 620
     500 if (J == 0) go to 530
         if (J > 0) go to 540
  510    if ((JL <= 0) .and. (IHI /= ILOW)) go to 620
         if (J < JLIM) then
!                         Output an error message.
            me%idat(2) = JLIM
            me%idat(3) = 0
            go to 630
         end if
  520    JL = -JL
         go to 560
  530    if (KGO == 3) go to 520
         KFERR = me%ntolf + IHI - ILOW
         if (F(KFERR) == CM1) go to 510
!                         Set up error message, TOL must be -1.
            me%idat(1) = KFERR
            KGO = 11
            go to 650
  540    if (abs(JL) >= abs(J)) go to 620
  550    JL = J
  560    continue
  565 NXTCHK = NXTCHK + 3
      INTCHK(NXTCHK-2) = ILOW
      INTCHK(NXTCHK-1) = IHI - ILOW + 1
      go to (30, 110, 120, 150), KGO
!
!     **** AN ERROR HAS BEEN MADE
!                  Error in setting up TSPECS for extra output
  600 IHI = IHI + 2
  610 ILOW = -me%iop(5)
      go to 630
!                  Error in KORD indices
  620 me%idat(2) = abs(JL) + 1
      me%idat(3) = me%nte
!                  Set up for print of message about KORD
  630 me%idat(1) = INTCHK(NXTCHK)
  640 me%idat(4) = IHI
      me%idat(5) = KORD(IHI)
!
! ***************** Process Errors *************************************
!
  650 me%kord2i = -4
      MACT(4) = LTXTAF
      if (KGO >= 8) MACT(4) = -1
      MACT(6) = MLOC(KGO)
      CALL DMESS(MACT, MTXTAA, me%idat, me%fdat)
      if (KGO < 8) then
         MACT(10) = ILOW
         MACT(13) = ILOW
         MACT(15) = -min(IHI+2, IDIMK)
         CALL MESS(MACT(9), MTXTAB, KORD)
         if (KGO <= 4) go to 565
      end if
!              5   6   7    8    9   10   11  12
      go to (100, 25, 25, 320, 100, 150, 660, 25), KGO - 4
  660 KGO = 4
      go to 565
    end subroutine diva
!*************************************************************************

!*************************************************************************
!>
!  Main subroutine for variable order integration of ordinary
!  differential equations
!
!### History
!  * 1989-02-24 DIVAA  Krogh   Big error with BETA(2)=1+epsilon -- looped
!  * 1988-07-27 DIVAA  Krogh   Fixed to allow restart on a restart.
!  * 1988-03-07 DIVAA  Krogh   Initial code.

    recursive subroutine DIVAA(me, TSPECS, Y, F, KORD, DIVAF, DIVAO)

      class(diva_class), intent(inout) :: me

      integer KORD(*)
      real(wp) TSPECS(*), Y(*)
      real(wp) F(*)
      procedure(diva_func) :: DIVAF, DIVAO

      real(wp), parameter :: CMP75 = -0.75_wp
      real(wp), parameter :: C0 = 0.0_wp
      real(wp), parameter :: C1M5 = 1.0e-5_wp
      real(wp), parameter :: C1M3 = 1.0e-3_wp
      real(wp), parameter :: C2P5M3 = 2.5e-3_wp
      real(wp), parameter :: C8M3 = 8.0e-3_wp
      real(wp), parameter :: EIMINO = C8M3 !! see EIMINO in the variable glossary
      real(wp), parameter :: EXR = 0.1_wp  !! see EXR in the variable glossary
      real(wp), parameter :: CP0625 = 0.0625_wp
      real(wp), parameter :: CP1 = 0.1_wp
      real(wp), parameter :: CP25 = 0.25_wp
      real(wp), parameter :: CP3 = 0.3_wp
      real(wp), parameter :: CP4 = 0.4_wp
      real(wp), parameter :: CP5 = 0.5_wp
      real(wp), parameter :: CP875 = 0.875_wp
      real(wp), parameter :: C1 = 1.0_wp
      real(wp), parameter :: C1P125 = 1.125_wp
      real(wp), parameter :: C1P3 = 1.3_wp
      real(wp), parameter :: C2 = 2.0_wp
      real(wp), parameter :: C6 = 6.0_wp
      real(wp), parameter :: C10 = 10.0_wp
      real(wp), parameter :: C16 = 16.0_wp
      real(wp), parameter :: C4096 = 4096.0_wp
!
      integer I, J, K, J1, J2, L, LX
      real(wp) XP, XP1

!
!                      Declarations for error message processing.
!
      integer MACT(17), MLOC(8)

      integer, parameter :: MENTXT = 23
      integer, parameter :: MERET  = 51
      integer, parameter :: MEEMES = 52
      integer, parameter :: METEXT = 53
!
! ********* Error message text ***************
![Last 2 letters of Param. name]  [Text generating message.]
!AA DIVAA$B
!AB At: TN=$F, KSTEP=$I, with H=$F$E
!AC A previously reported error was fatal.$E
!AD Print points not properly ordered: TSPEC($I)=$F$E
!AE An error tolerance of 0 requires setting special flags.  $B
!AF Step size reduced too fast, doing a restart.  $B
!AG H is so small that TN + H = TN.  $B
!AH Error tolerance too small.  $B
!AI Step size at end of start < HMIN=$F, $B
!AJ Error estimates require a stepsize < HMIN=$F, $B
!AK (Estimated Error) / (Requested Error) for equation $I is $F.  $B
!AL Tolerance $I is F($I) = $F.$B
!AM Tolerance $I is F($I) * F($I) = $F * $F = $F.$B
!AN   Replacing F($I) with $F.$E

     integer, parameter :: LTXTAA =   1
     integer, parameter :: LTXTAB =   8
     integer, parameter :: LTXTAC =  40
     integer, parameter :: LTXTAD =  80
     integer, parameter :: LTXTAE = 129
     integer, parameter :: LTXTAF = 189
     integer, parameter :: LTXTAG = 237
     integer, parameter :: LTXTAH = 272
     integer, parameter :: LTXTAI = 302
     integer, parameter :: LTXTAJ = 342
     integer, parameter :: LTXTAK = 390
     integer, parameter :: LTXTAL = 455
     integer, parameter :: LTXTAM = 484
     integer, parameter :: LTXTAN = 531

     character MTXTAA(3) * (186)
!

    integer, parameter :: LOCM = 32 * 256
!                               KORD1I   Severity   Loc. message
    integer, parameter :: MLOCAC = 23 + 32 * (99 + 256 * LTXTAC)
    integer, parameter :: MLOCAD = 13 + 32 * (38 + 256 * LTXTAD)
    integer, parameter :: MLOCAE = 22 + 32 * (38 + 256 * LTXTAE)
    integer, parameter :: MLOCAF =  3 + 32 * (14 + 256 * LTXTAF)
    integer, parameter :: MLOCAG = 21 + 32 * (38 + 256 * LTXTAG)
    integer, parameter :: MLOCAH =  2 + 32 * (25 + 256 * LTXTAH)
    integer, parameter :: MLOCAI = 11 + 32 * (38 + 256 * LTXTAI)
    integer, parameter :: MLOCAJ = 12 + 32 * (38 + 256 * LTXTAJ)
!
      data MTXTAA/'DIVAA$BAt: TN=$F, KSTEP=$I, with H=$F$EA previously r&
     &eported error was fatal.$EPrint points not properly ordered: TSPEC&
     &($I)=$F$EAn error tolerance of 0 requires setting special flags. $&
     & ','$BStep size reduced too fast, doing a restart.  $BH is so smal&
     &l that TN + H = TN.  $BError tolerance too small.  $BStep size at$&
     & end of start < HMIN=$F, $BError estimates require a steps','ize <&
     & HMIN=$F, $B(Estimated Error) / (Requested Error) for equation $I$&
     & is $F.  $BTolerance $I is F($I) = $F.$BTolerance $I is F($I) * F(&
     &$I) = $F * $F = $F.$B  Replacing F($I) with $F.$E'/
      data MLOC / MLOCAC, MLOCAD, MLOCAE, MLOCAF, MLOCAG, MLOCAH,       &
     &   MLOCAI, MLOCAJ /
!
!                      1 2 3 4       5 6       7       8 9      10
      integer, parameter :: MACT_0(*) = [MEEMES, 0, 0, 0, MENTXT, 0, METEXT, MENTXT, 0, &
          METEXT, MENTXT, 0, METEXT, MENTXT, LTXTAN, METEXT, MERET]
!           11 12      13      14      15      16     17
!
!
! ************** START OF EXECUTABLE CODE ******************************
!
      ! Continuing after a user requested return (KORD(1) < 0 set in DIVAF
      ! or DIVAO): continue as if KORD(1) had not been changed.
      ! message action templates (set on each call: no saved state)
      MACT = MACT_0
      if (me%usrret) then
         me%usrret = .false.
         if (KORD(1) < 0) KORD(1) = me%kord1i
      end if
  660 if (me%kord2i == 0) go to 1380
      if (me%kord2i > 0) go to 1840
  670 if (me%kord2i == -1) go to 2140
      if (me%kord2i == -5) go to 720
      if (me%kord2i+8 == 0) go to 710
      go to 1840
!     **** SPECIAL OUTPUT CASE (EXTRAPOLATION OR GSTOP)
  680 go to (1220, 1190, 830, 690, 690, 2190), me%iop(17)
!     **** RESET TMARK BEFORE GOING WHERE DIRECTED BY KEXIT
  690 me%iop(17) = me%iop(17) - 2
      go to 1890
!     **** USER HAS REQUESTED A RESTART
  700 me%kord2i = -5
      me%igflg = 0
      if ((KORD(2) >= 2) .and. (me%lsc < 3)) me%kord2i = -8
      if ((me%kord1i <= 3) .or. (me%kord1i == 5)) go to 1890
      if (me%kord2i == -5) go to 720
!                Set up for a discontinuity
  710 XP = TSPECS(1)
      if (KORD(2) == 3) then
!                Adjust for discontinuity in Y
         J = 0
         do 712 I = 1, me%nte
            if (me%nkdko /= 0) me%kordi = KORD(me%nkdko + I -1)
            K = 1
            J = J + me%kordi
            XP1 = Y(J)
  711       Y(me%nyny + J - K) = Y(me%nyny + J - K) + XP1
            if (K < me%kordi) then
               XP1 = Y(J-K) + (me%tn - XP) * XP1 / dble(K)
               K = K + 1
               go to 711
            end if
  712    continue
      else
         me%igflg = -3
      end if
      me%disadj = me%g(1,1)
      XP1 = (XP - me%tn) / me%xi(1)
      if (XP1 < CP25) then
         K = 1
         if (XP1 < CMP75) K = 2
         TSPECS(1) = me%tn - me%xi(K)
         TSPECS(2) = 2.0_wp*(me%tn - TSPECS(1))
         call DIVAIN(me, TSPECS(1), Y, F, KORD)
         do 713 J = 1, me%ny
            Y(me%nyny + J - 1) = Y(J)
  713    continue
!          Move difference tables back one step
         me%tn = TSPECS(1)
  714    call DIVABU(me, F, KORD)
         if (K == 2) then
            me%ksc = max(me%ksc - 1, 1)
            do 715 K = max(1, me%ksc), me%iop(11)-1
               me%beta(K+1) = me%beta(K) * (me%xi(K) / (me%xi(K+1) - me%xi(1)))
  715       continue
            K = 0
            go to 714
         end if
      end if
!      Take step to discontinuity.
      me%g(1,1) = (XP - me%tn)
      me%erep = -abs(me%erep)
      me%kis = 1000
      me%ldis = 1
      me%lsc = 0
      me%linc = 0
      me%hincc = C1P125
      me%ksstrt = me%kstep + 2
      go to 1115
! ********
! INITIALIZE FOR STARTING AN INTEGRATION
! ********
  720 me%g(1,1) = TSPECS(2)
      me%lsc = 8
      me%linc = -5
      me%lincd = 64
      me%ldt = -4
      me%kqmaxi = 0
      me%eimin = CP3
      me%eave = C10
      me%xi(1) = C0
      me%igflg = 0
      me%kis = 0
      me%ksstrt = 0
      me%robnd = 0.0_wp


! GO COMPUTE INITIAL DERIVATIVES
  730 me%kord2i = -6
!++  Code for VAREQ is active
      me%ics = 0
      me%icf = me%ne
!++  End
  740 me%kord1i = me%kpred
      go to 1360
!   RETURN AFTER COMPUTING INITIAL (OR NOISE TEST) DERIVATIVES
  750 continue
!++  Code for VAREQ is active
      if (me%iop(18) == 0) go to 790
!.    **** SPECIAL LOGIC TO COMPUTE VARIATIONAL DERIVATIVES
  760 if (me%kord1i == 3) go to 770
      me%kord1i = 3
      KORD(3) = 0
  770 if (me%icf == me%nte) go to 790
      if (me%kord2i == -6) then
         if (me%ics == 1) go to 790
      end if
      me%ics = me%icf + 1
  780 KORD(3) = KORD(3) + 1
      me%icf = me%iop(18) + KORD(3)
      me%icf = abs(KORD(me%icf))
      if (me%icf == 0) go to 780
      go to 1360
!++  End
  790 me%ics = 1
      me%icf = me%ne
!++  Code for VAREQ is active
      if (me%kord2i == 0) then
         if (me%erep <= 0) go to 2220
         go to 1430
      end if
!++  End
      if (me%linc + 5 == 0) go to 810
      go to 1490
! END OF SPECIAL CODE FOR INITIALIZATION AT THE START
! ********
! UPDATE VARIABLES TO PREPARE FOR NEXT STEP
! ********
  800 me%ldt = 0
      me%eimin = C2P5M3+me%eimin*(C6*me%eave+me%eimax)/((me%eimin+C1)*(C6*me%eimax+me%eave))
  810 do 820 J = 1, me%ny
  820    Y(me%nyny + J - 1) = Y(J)
      me%tn = TSPECS(1)
! ********
! TEST FOR VARIOUS TYPES OF OUTPUT
! ********
!     TEST FOR END OF STEP OUTPUT (OR IF DUMP OUTPUT TO BE TESTED FOR)
      if (me%iop(6) == 0) go to 840
!   SET UP FOR END OF STEP OUTPUT
      me%kord1i = 6
      go to 1810
!     SET UP AFTER OTHER COMPUTATIONS HAVE BEEN MADE (TSPECS(1)/=TN)
  830 me%kord1i = 6
      go to 860
!     TEST FOR AN OUTPUT POINT
  840 if (me%g(1,1) * (me%tmarka(1) - me%tn) <= 0) go to 1760
!     TEST FOR TOO MANY STEPS OUTPUT
  850 continue
      if (me%ksout > me%kstep) go to 890
      me%kord1i = 4
  860 if (TSPECS(1) == me%tn) go to 1810
!     GO INTERPOLATE VALUES AT END OF LAST STEP
  870 TSPECS(1) = me%tn
      go to 1780
!     CONTINUE AFTER TOO MANY STEPS OUTPUT
  880 continue
      me%ksout = me%kstep + me%iop(4)
  890 continue
!++  Code for DUMP is active
      if (me%iop(9) == 0) go to 920
!++  Code for DUMP is active
      me%kqmxis = me%kqmaxi
      me%kis = me%kis + 1
      if (me%kis /= 0) go to 920
!.   TIME TO DUMP THE SOLUTION
  900 me%kord1i = 9
!.    SET TO UPDATE THE DIFFERENCE TABLE
      if (me%ldt == 1) go to 1810
! Note that doing this update can lead to very small differences in the
! results because of round off differences.
      me%ldt = -2
      go to 1780
!++  End
! RETURN AFTER DUMPING THE SOLUTION
  910 continue
!++  Code for DUMP is active
      me%kis = 2
!.    TEST IF SOLUTION DUMP DUE TO RESTART, END, OR
!.    DROP IN INTEG. ORDER
      if (me%linc < 0) then
         if (me%linc + 6 < 0) go to 1860
         if (me%linc + 6 == 0) go to 1750
         go to 1180
      end if
!++  End
! END OF TESTING FOR VARIOUS TYPES OF OUTPUT
!   TEST IF STEPSIZE MAY BE INCREASED OR IF TESTS SHOULD BE MADE
!   FOR DECREASING THE STEPSIZE (OR IF STARTING OR USER SELECTING H)
  920 me%kstep = me%kstep + 1
      if (me%linc == 0) go to 980
      if (me%linc > 0) go to 940
  930 continue
!     **** ONLY POSSIBLE VALUES AT THIS POINT ARE
!          LINC = -2 OR -5
      if (me%linc + 5 == 0) go to 1110
      go to 1120
! ********
! ERROR ESTIMATES INDICATE STEPSIZE CAN BE INCREASED
! ********
  940 me%hc = me%hincc
      if (me%linc > 1) me%hc = me%hc ** me%linc
      me%g(1,1) = me%hc * me%g(1,1)
!     TEST IF NEW STEPSIZE IS TOO BIG
      if (abs(me%g(1,1)) > me%hmax) then
         if (me%hmax <= 0) go to 970
         go to 960
      end if
  950 me%eave = me%eimax
      me%robnd = CP3 + me%hincc
      go to 1110
!     NEW STEPSIZE IS TOO BIG
  960 if (abs(me%xi(1)) >= me%hmaxp9) go to 970
      me%g(1,1) = sign(me%hmax, me%g(1,1))
      go to 950
!     RESTORE THE OLD STEPSIZE
  970 me%g(1,1) = me%xi(1)
      me%linc = 0
      go to 1150
! END OF CODE FOR CASE WHEN ERROR ESTIMATES INDICATE STEPSIZE INCREASE
! ********
! TEST IF ESTIMATED ERRORS INDICATE STEPSIZE SHOULD BE DECREASED
! ********
  980 me%robnd = C1P3
      if (me%eimax <= me%eave) go to 990
      me%eave = me%eave + CP4 * (me%eimax - me%eave)
      if ((me%eimax * me%emax) < C1M3) go to 1000
      go to 1010
  990 me%eave = me%eimax
      if ((me%eimax * me%emax) >= me%eimin) go to 1010
 1000 me%robnd = CP3 + (me%sigma(me%kqmaxs)/me%sigma(me%kqmaxs-1))
      go to 1180
!     TEST IF STEPSIZE SHOULD BE REDUCED
 1010 if (me%emax * me%eimax < EXR * me%eave) go to 1180
! ********
! ERROR ESTIMATES INDICATE STEPSIZE SHOULD BE REDUCED
! ********
      me%hc = me%hdec
      if (me%eimin <= EIMINO) go to 1030
      me%eimin = EIMINO
      me%hc = CP875
 1030 me%g(1,1) = me%hc * me%xi(1)
      if (me%lsc == 1) go to 1080
      if (me%lsc > 1) go to 1090
 1040 if (abs(me%g(1,1)) >= me%hmin) go to 1090
      if (abs(CP875*me%xi(1)) <= me%hmin) then
         if (me%linc < 0) go to 1050
         go to 970
      end if
      me%g(1,1) = sign(me%hmin, me%g(1,1))
      go to 1090
!     STEPSIZE IS TOO SMALL TO BE REDUCED
!     SET UP ERROR INDICATORS AND PREPARE FOR RETURN TO USER
 1050 me%kord1i = 8
      go to 2240
!     PROCEED WITH CURRENT STEPSIZE DESPITE ERROR BEING TOO BIG
 1070 me%g(1,1) = me%xi(1)
      TSPECS(2) = me%g(1,1)
      me%emax = C0
      me%linc = 0
      if (me%kord1i < 2) go to 1420
      go to 1430
!     SET LSC TO END STARTING PHASE
 1080 me%lsc = 2
!     CHECK IF REPEATING A STEP
 1090 if (me%linc /= -1) go to 1110
!   WHEN REPEATING A STEP, BACK UP THE DIFFERENCES AND STEPSIZE INFO.
 1100 call DIVABU(me, F, KORD)
!   TEST IF NOISE TEST (LINC = -7) OR IF H IS NOT
!     BEING CHANGED (LINC = -4)
      if (me%linc + 4 < 0) go to 1780
      if (me%linc + 4 == 0) go to 1180
! ********
! STEPSIZE IS TO BE CHANGED
! ********
 1110 continue
! MODIFY STEPSIZE TO REDUCE ROUNDOFF ERROR IN ACCUMULATING INDEP. VAR.
      me%aa_tp = C2 * abs(me%tn) + C4096 * abs(me%g(1,1))
      me%aa_tp = (me%aa_tp + abs(me%g(1,1))) - me%aa_tp
      if (me%aa_tp /= C0) me%g(1,1) = sign(me%aa_tp, me%g(1,1))
!     TEST IF NEW STEPSIZE SELECTED ACTUALLY GIVES A CHANGE
      if (me%g(1,1) == TSPECS(2)) go to 1140
 1115 TSPECS(2) = me%g(1,1)
      if (me%iop(8) == 0) go to 1140
!     SETUP TO TELL USER ABOUT STEPSIZE CHANGE (OR TO CHANGE STEPSIZE)
 1120 me%kord1i = 8
      go to 860
!     RETURN AFTER TELLING USER ABOUT STEPSIZE CHANGE
 1130 me%g(1,1) = TSPECS(2)
 1140 if (me%g(1,1) /= me%xi(1)) me%kqicon = -1
 1150 me%hc = min(EOVEP2, abs(me%g(1,1))) / EEPS2
! ********
! PREPARE FOR BEGINNING A NEW STEP
! ********
      if (me%linc > 0) then
         me%linc = min(me%linc, me%lincq) + me%lincq
         go to 1190
      end if
 1180 me%linc = me%lincd
 1190 if (me%hc > abs(me%tn)) go to 1200
!     **** GIVE SINGULARITY DIAGNOSTIC
      me%kord1i = 5
      go to 2240
 1200 TSPECS(1) = me%tn + me%g(1,1)
      if (me%lex == 0) go to 1250
      if (me%g(1,1) * (TSPECS(1) - me%tmarka(2)) < C0) go to 1250
      TSPECS(1) = me%tmarka(2)
      me%g(1,1) = me%tmarka(2) - me%tn
      me%linc = 64
      if (me%lex > 0) go to 1240
      if ((me%lsc < 4) .and. (me%g(1,1) / me%xi(1) < CP3)) go to 1230
 1220 me%g(1,1) = CP875 * me%g(1,1)
      go to 1110
!     **** GIVE OUTPUT AT CURRENT TMARK (WITH EXTRAPOLATION)
 1230 me%kord1i = -me%kmark
      go to 1770
!     **** INTEGRATE TO TMARKX
 1240 me%kqicon = -1
!   TEST IF SUBROUTINE FOR COMPUTING INTEGRATION COEFF. SHOULD BE CALLED
 1250 continue
!++  Code for ~STIFF is active
      if (me%kqmaxi < me%kqicon) go to 1320
!++  End
!   GO COMPUTE COEFFICIENTS REQUIRED FOR THE INTEGRATION
!     TEST IF STARTING
      if (me%lsc < 7) go to 1310
 1260 me%kqmaxi = 2
!   INITIALIZE FOR EQUATIONS WHICH ARE NOT STIFF
 1270 me%kqmaxd = 0
      call DIVAHC(me)
      J = me%ndtf
      do 1300 I = 1, me%nte
         KORD(I + 3) = 1
!     INITIALIZE THE DIFFERENCE TABLE
         if (me%ldt == -4) F(J) = F(I)
         F(J + 1) = C0
         F(J + 2) = C0
 1290    continue
         J = J + me%numdt
 1300    continue
      if (me%lsc == 5) go to 1340
      me%lsc = 7
      me%ldt = 1
      go to 1330
!   INTEGRATION IS NOT BEING STARTED
 1310 K = KORD(me%kemax + 3)
      me%sigmas = me%sigma(K)
      call DIVAHC(me)
!     **** ADJUST EAVE
      me%aa_tps1 = me%beta(K)
      if (me%aa_tps1 > C1) me%aa_tps1 = CP5 * me%aa_tps1 + CP5
      me%eave = me%eave * me%aa_tps1 * (me%sigma(K) / me%sigmas)
!     TEST BELOW USED TO GET SAME RESULTS WITH/WITHOUT EXTRA EQUATIONS
      if (K > me%kqicon) me%lsc = max(me%lsc, -3)
! END OF SPECIAL LOGIC FOR CASE WHEN INTEG. COEFF. ROUTINE IS CALLED
 1320 continue
! ********
! PREDICT Y
! ********
 1330 continue
!++  Code for ~ARGM is active
      call DIVAPR(me, Y, Y(me%nyny), F, KORD)
!     GO GET PREDICTED DERIVATIVES
 1340 me%kord1i = me%kpred
! ********
! CALL DIVAF  (OR RETURN)
! ********
 1350 me%kord2i = 0
 1360 KORD(1) = me%kord1i
      KORD(2) = 0
      if (me%iop(13) /= 0) return
      call DIVAF(me, TSPECS(1), Y, F, KORD(1))
!     TEST FOR SPECIAL USER RETURN
 1380 if (KORD(1) < 0) go to 2120
!     TEST FOR SPECIAL CASE
      if (me%kord2i /= 0) go to 660
! ********
! TRANSFER CONTROL TO PROPER PLACE AFTER COMPUTING DERIVATIVES
! ********
      if (me%kord1i < 2) go to 1400
      if (me%kord1i == 2) go to 800
 1390 continue
!++  Code for VAREQ is active
      if (me%ics <= me%icf) go to 1410
      go to 760
!++  End
! ********
! PREPARE FOR CORRECTING, AND CORRECT Y
! ********
 1400 me%itolep = 0
      me%ilgrep = 0
      me%iy = 1
      me%eimax = C1M5
      me%emax = C0
      me%kqmaxi = 2
      me%kqmaxs = 2
 1410 continue
!++  Code for ~ARGM is active
      call DIVACR(me, Y, F, KORD, F(me%ntolf), KORD(me%iop(16)))
!     TEST IF ESTIMATED ERROR IS TOO BIG (OR IF DIAGNOSTIC CALLED FOR)
      if (me%emax > me%erep) then
         if (me%erep <= 0) go to 2210
         go to 1670
      end if
 1420 continue
!++  Code for VAREQ is active
      if (me%iop(18) /= 0) go to 760
!++  End
 1430 me%kord1i = 2
!     TEST IF NOISE APPEARS TO LIMIT PRECISION
      if (me%emax < C0) go to 1470
!++  Code for ~STIFF is active
      if (me%lsc == 0) go to 1360
      if (me%lsc > 0) go to 1610
!     SET LSC=0 IF NOISE NO LONGER APPEARS TO LIMIT PRECISION
!     OR IF THE END OF THE STARTING PHASE HAS BEEN REACHED
 1450 me%lsc = 0
 1460 if (me%method < 0) go to 800
      go to 1350
! ********
! NOISE APPEARS TO BE LIMITING PRECISION
! ********
 1470 continue
      if (me%lsc <= 0) me%lsc = max(me%lsc - 1, -me%kqmaxs)
      if (me%lsc == -1) go to 1460
      if (abs(me%emax) < EXR) go to 1590
      me%linc = -7
      me%aa_tps2 = (C1 + me%beta(me%noiseq - 1)) ** me%noiseq
      if (me%snoise < EEPS10 * me%aa_tps2) go to 1550
      me%aa_tp = sign(EEPT75 * abs(me%tn) + OVTM75, me%g(1,1))
      if (abs(me%aa_tp) > abs(me%g(1,1))) go to 1550
      TSPECS(1) = me%tn + me%aa_tp
      me%kord1i = 0
!     **** GO TO BACK UP THE DIFFERENCES AND GET F(TSPECS(1))
      go to 1100
!     **** SOLUTION HAS BEEN INTERPOLATED AND F COMPUTED
 1490 continue
      me%kord1i = 0
      me%linc = me%linc - 1
      if (me%linc + 9 < 0) go to 1510
      if (me%linc + 9 == 0) go to 1520
 1500 TSPECS(1) = me%tn + (me%aa_tp + me%aa_tp)
      me%aa_tp1 = F(me%kemax)
      me%aa_tp2 = F(me%ndtf + me%numdt * me%kemax - me%numdt)
      go to 1780
!     **** COMPUTE 2-ND DIFFERENCE AT CLOSE SPACED T VALUES
 1510 me%aa_tp2 = me%aa_tp3
 1520 me%aa_tp3 = F(me%kemax)
      me%aa_tps1 = abs((me%aa_tp3 - me%aa_tp1) - (me%aa_tp1 - me%aa_tp2))
      if ((C16 * me%aa_tps1 * me%aa_tps2) >= me%dnoise) then
         if (me%linc + 9 == 0) go to 870
         go to 1550
      end if
 1530 continue
      me%aa_tps2 = CP25 * me%snoise / me%rbq(me%noiseq)
      do 1540 K = 2, me%numdt
         me%aa_tps1 = me%aa_tps1 + me%aa_tps1
         me%rbq(K) = max(me%aa_tps1, me%aa_tps2 * me%rbq(K))
 1540    continue
      me%linc = 0

!FTK Next two lines added 2009-10-15
      if (abs(me%emax) < me%erep) go to 1460
!FTK  LINC = -1  And then on 2015-03-14 commented out this line

      me%g(1,1) = CP875 * me%g(1,1)
      go to 1040
!     **** SET UP TO GIVE NOISE DIAGNOSTIC
 1550 me%kord1i = 6
      go to 2240
!     **** AFTER GIVING NOISE DIAGNOSTIC
 1560 me%kord1i = 2
      if (KORD(2) >= 0) then
        me%aa_tps1 = EEPS10
!FTK Next line added 2009-10-15
        if (me%aa_tps1 < 0.49_wp * me%rbq(2)) go to 1530
      end if
!     **** SET NEW VALUE FOR OFFENDING TOL
      F(me%ntolf + me%itolep - 1) = me%fdat(7)
      if (me%linc + 7 /= 0) go to 1180
 1570 me%linc = 0
 1580 if (me%lsc <= 0) go to 1460
      go to 1610
!     **** CHANGE HINCC AND ADJUST SIGMA( )
 1590 if (me%lsc /= -4) go to 1580
      if (me%hincc == C1P125) go to 1580
      me%aa_tps1 = C1P125 / me%hincc
      me%aa_tps2 = 1.0_wp
      do 1600 K = 2, me%iop(11)
         me%aa_tps2 = me%aa_tps2 * me%aa_tps1
         me%sigma(K) = me%sigma(K) * me%aa_tps2
 1600    continue
      me%eave = me%eave * me%aa_tps1 ** (1-KORD(me%kemax+3))
      me%lincd = 6
      me%lincq = 12
      me%hincc = C1P125
      go to 1460
!   END OF CODE FOR CASE WHEN NOISE APPEARS TO LIMIT PRECISION
! ********
! SPECIAL LOGIC FOR STARTING THE INTEGRATION
! ********
 1610 if (me%lsc == 1) go to 800
      me%lsc = me%lsc - 1
      if (me%lsc == 2) go to 1640
      if (me%lsc > 2) go to 1650
 1620 if (me%eimax <= (CP0625*me%eave*(me%sigma(me%kqmaxs)/me%sigmas)*(me%beta(me%kqmaxs+  &
     &   1))**2)) go to 800
 1630 me%ksstrt = me%kstep + 2
!   TEST IF STEPSIZE IS TOO SMALL BEFORE ENDING STARTING PHASE
      if (abs(me%g(1,1)) >= me%hmin) go to 1450
!     GIVE DIAGNOSTIC FOR STEPSIZE TOO SMALL AT END OF START
      me%kord1i = 7
      go to 2240
!   SET LSC TO DO ONE DERIVATIVE EVAL. PER STEP
 1640 me%lsc = 1
      go to 800
!     TEST IF FIRST TIME THROUGH THE FIRST STEP
 1650 if (me%lsc == 6) go to 1340
!     END STARTING PHASE IF CONVERGENCE OF CORRECTOR ITERATES TOO SLOW
      if (me%ldt == -5) go to 1660
      me%lsc = min(me%lsc, 4)
      go to 800
 1660 me%ldt = 0
      if (me%lsc == 4) go to 1630
      go to 1260
! END OF SPECIAL LOGIC FOR STARTING THE INTEGRATION
! ********
! ESTIMATED ERROR IS TOO BIG
! ********
 1670 if (me%beta(2) < C1) go to 1690
      if (me%beta(2) == C1) go to 1730
 1680 me%hc = C1 / me%beta(2)
      if (me%beta(2) >= C1P125) go to 1740
 1690 if (me%beta(2) > CP1) go to 1730
!   REQUIRED STEPSIZE REDUCTION IS TOO RAPID -- GIVE A DIAGNOSTIC
      me%kord1i = 4
      go to 2240
!
!     TEST KORD(2) AFTER ABOVE DIAGNOSTIC OR A DISCONTINUITY DIAGNOSTIC
 1700 continue
      if (KORD(2) == 0) go to 1730
!  TEST IF SOLUTION MUST BE DUMPED BEFORE A RESTART
 1710 me%linc = -1
!++  Code for DUMP is active
      if (me%iop(9) == 0) go to 1750
      if (me%kis == 2) go to 1750
      me%linc = -6
!.    GO DUMP SOLUTION BEFORE REPEATING THE STEP
 1720 me%kqmaxi = me%kqmxis
!++  Code for DUMP is active
      call DIVABU(me, F, KORD)
      go to 900
!++  End
!   SET UP TO REPEAT THE STEP
 1730 me%hc = CP5
 1740 me%linc = -1
      if (me%lsc <= 3) go to 1030
!   RESTART THE INTEGRATION IF ERROR IS TOO BIG ON FIRST OR SECOND STEP
! LOOP TO SELECT A NEW INITIAL STEPSIZE
 1750 me%lsc = 7
 1755 me%g(1,1) = me%g(1,1) * CP5
      me%emax = me%emax * CP25
      if (me%emax >= CP3) go to 1755
      go to 1090
!   END OF SELECTING A NEW INITIAL STEPSIZE
! END OF LOGIC FOR CASE WHEN ESTIMATED ERROR IS TOO BIG
! ********
! INTEGRATION HAS REACHED AN OUTPUT POINT
! ********
 1760 if (me%kmark == 0) go to 1920
      me%kord1i = min(me%kmark, 5)
      KORD(3) = me%kmark
      if (TSPECS(1) == me%tmarka(1)) go to 1790
 1770 TSPECS(1) = me%tmarka(1)
 1780 call DIVAIN(me, TSPECS(1), Y, F, KORD)
 1790 continue
      if (me%kord1i == 0) go to 730
      if (me%kord1i > 0) go to 1810
!   OUTPUT POINT IS OBTAINED BY EXTRAPOLATION
 1800 continue
!++  Code for EXTRAP is active
      me%kord1i = -me%kord1i
      me%kord2i = -7
      me%iop(17) = 4
!.  TEST IF GSTOP-S ARE PRESENT
!++  Code for EXTRAP &  GSTOP is active
      if (me%ngtot == 0) go to 1820
      me%igflg = 4
      me%iop(17) = 2
      me%kord1i = 7
      if (me%iop(7) == 0) go to 1820
      go to 740
!++  End
! ********
! CALL DIVAO  (OR RETURN)
! ********
 1810 me%kord2i = 1
 1820 KORD(1) = me%kord1i
      KORD(2) = 1
      if (me%iop(14) /= 0) return
      call DIVAO(me, TSPECS(1), Y, F, KORD(1))
!     TEST FOR SPECIAL USER RETURN OR FOR A RESTART
!++  Code for DUMP is active
 1840 if (KORD(1) > 0) go to 1880
 1850 if (me%iop(9) == 0) go to 1870
!.    **** GO DUMP THE SOLUTION
      me%linc = -7
      me%itolep = KORD(1)
      me%idat(1) = KORD(2)
      me%neptol = me%kord1i
      if (me%lsc /= 8) go to 900
 1860 me%linc = min(0, me%lincd)
      me%kord1i = me%neptol
      KORD(1) = me%itolep
      KORD(2) = me%idat(1)
 1870 if (KORD(1) < 0) go to 2120
      if (KORD(1) == 0) go to 700
      go to 2100
!++  End
 1880 if (me%kord2i < 0) go to (2140, 1810, 1350, 2110, 720, 750, 680,  &
     &   710), -me%kord2i
      if (me%kord2i == 0) go to 1380
! ********
! TRANSFER CONTROL TO PROPER PLACE AFTER OUTPUT
! ********
 1890 if (me%kord1i < 5) go to 1910
      if (me%kord1i == 5) go to 1930
 1900 if (me%kord1i < 8) go to 840
      if (me%kord1i == 8) go to 1130
      go to 910
 1910 if (me%kord1i == 3) go to 1930
      if (me%kord1i > 3) go to 880
!   GET NEW TOUT
 1920 me%tout = TSPECS(1) + TSPECS(3)
! GET NEW TMARK (NEXT INDEP. VAR. OUTPUT POINT)
 1930 XP = me%tmarka(1)
      K = me%kmark
      me%tmarka(1) = me%tout
      me%kmark = 2
      me%lex = 0
      if (me%iop(5) == 0) go to 1980
      if (me%iop(5) > 0) go to 1970
 1940 I = -me%iop(5)
 1950 I = I + 3
      J1 = KORD(I - 3)
      if (J1 < 0) go to 1950
      if (J1 == 0) go to 1980
 1960 J2 = KORD(I - 2)
      L = KORD(I - 1)
      go to 1990
 1970 J1 = 5
      J2 = me%iop(5)
      L = 0
      if (J2 >= J1) go to 1990
 1980 J1 = 4
      J2 = 4
      L = me%iop(3)
!
!     **** LOOP TO SET NEW TMARK (AND TMARKX)
 1990 do 2060 J = J1, J2
!        **** TEST IF EXTRAPOLATION NOT POSSIBLE
         if (L == 0) go to 2010
         LX = 2
         if (me%lex == 0) go to 2030
         go to 2020
 2000    me%lex = L
 2010    LX = 1
    2020 if (me%g(1,1) * (TSPECS(J) - me%tmarka(LX)) >= 0) go to 2060
 2030    if (J == 4) go to 2050
         if (me%g(1,1) * (TSPECS(J) - XP) < 0) go to 2060
         if (me%g(1,1) * (TSPECS(J) - XP) > 0) go to 2050
 2040    if ((K >= J) .or. (K == 3)) go to 2060
 2050    me%tmarka(LX) = TSPECS(J)
         if (LX == 2) go to 2000
         me%kmark = J
 2060    continue
      ! Process the next block of option 5 output points (K5 < 0), but not
      ! after TSPECS(4) has been processed (J1 = 4), which is always last.
      ! (Original MATH77 code looped forever here when K5 < 0.)
      if ((me%iop(5) < 0) .and. (J1 /= 4)) go to 1950
      if (J1 /= 4) go to 1980
      if (me%kmark == 4) me%kmark = 3
!     **** TEST IF NEW TMARK IS ACCEPTABLE
      if (me%g(1,1) * (XP - me%tmarka(1)) == 0) go to 2080
      if (me%g(1,1) * (XP - me%tmarka(1)) > 0) go to 2090
 2070 if (me%kord2i == 1) go to 840
      go to 670
 2080 if (K /= me%kmark) go to 2070
!++  Code for DUMP is active
      if (me%kord1i == 3) go to 1850
 2090 if (me%kord1i == 13) go to 2190
! SETUP TO INDICATE ERROR IN SPECIFICATION OF OUTPUT POINTS
      me%kord1i = 2
      me%idat(2) = me%kmark
      if (me%kmark <= 3) me%idat(2) = me%kmark + 1
      me%fdat(3) = TSPECS(me%idat(2))
      go to 2240
!     SET KORD1I=1 TO INDICATE THAT END OF INTEGRATION HAS BEEN REACHED
 2100 me%kord1i = 1
! ********
! RETURN TO USER
! ********
 2110 me%kord2i = -1
      KORD(1) = me%kord1i
      go to 2130
!     **** User requested return (KORD(1) < 0)
 2120 me%usrret = .true.
 2130 KORD(2) = -1
      return
! ********
! TRANSFER CONTROL TO PROPER PLACE AFTER RETURN TO USER
! ********
 2140 if (me%kord1i == 2) go to 1560
      if (me%kord1i > 2) go to 2160
 2150 me%kord2i = 1
      go to 1930
 2160 if (me%kord1i < 4) go to 1700
      if (me%kord1i == 4) go to 2200
 2170 if (me%kord1i == 13) go to 1930
      if (me%kord1i > 13) go to 2190
 2180 if (abs(me%g(1,1)) >= me%hmin) then
         if (me%kord1i == 11) go to 1450
         go to 1030
      end if
      if (KORD(2) == 0) then
         if (me%kord1i == 11) go to 800
         go to 1070
      end if
!   ERROR MESSAGES HAVE BEEN IGNORED -- COMPUTATION CAN NOT CONTINUE
 2190 me%kord1i = 1
      go to 2240
!
!        AFTER A DISCONTINUITY RETURN
 2200 me%linc = -4
      if (KORD(2) < 0) go to 1710
      if (KORD(2) == 0) go to 1730
      go to 1100
! ********
! PROBLEM ENCOUNTERED WHEN CORRECTING
! ********
 2210 if (me%ldis == 0) go to 2230
!           Extra checks when had a user specified discontinuity.
!++  Code for VAREQ is active
      if (me%iop(18) /= 0) go to 760
!++  End
 2220 me%kord1i = 2
      me%ldis = me%ldis + 1
      me%aa_tp = me%disadj / me%g(1,1)
      if (me%kis >= 1000) then
         if (me%ldis == 2) then
            if (me%kqmaxs <= 3) then
               me%ldis = 0
               me%erep = abs(me%erep)
               TSPECS(2) = me%g(1,1)*min(min(me%aa_tp, me%aa_tp**2),                       &
     &            (CP25 * EXR/me%emax)**0.333333333_wp)
               go to 720
            end if
            me%linc = -5
            if (me%iop(9) == 0) me%kis = 1001
            go to 800
         end if
         if (me%iop(9) == 0) me%kis = me%kis + 1
         if (me%kqmaxs <= me%ldis + 2) me%kis = me%ldis + 1
         me%linc = min(me%linc, me%ldis-2)
      end if
      if (me%ldis > 2*me%kqmaxs) then
         me%erep = abs(me%erep)
         me%ldis = 0
         if (me%emax > me%erep) go to 1670
         go to 1430
      end if
      if (me%aa_tp >= me%hincc**(me%linc+2)) then
         if ((me%ldis /= 3) .and. (me%aa_tp > dble(me%kqmaxs))) me%lsc = 1
         me%eimin = CP5
         me%eave = me%eave * me%aa_tp**8
      end if
      if (me%lsc == 2) go to 1630
      if (me%emax > EXR) go to 1730
      go to 1430
!
 2230 me%erep = abs(me%erep)
!++  Code for DUMP is active
      if (me%linc < -3) go to 1720
!++  End
!     BAD TOL
      me%kord1i = 3
! ********
! ERROR PROCESSING
! ********
 2240 me%fdat(1) = me%tn
      me%fdat(2) = me%g(1,1)
      me%idat(1) = me%kstep
      me%itolep = max(me%neptol, -me%neptol - 1)
      J = 3
      if (me%kord1i >= 7) then
         J = 4
         me%fdat(3) = me%hmin
      end if
      if (me%kord1i <= 3) then
         if (me%kord1i < 3) then
            K = 8
         else
            MACT(9) = LTXTAL
            me%fdat(3) = C0
            me%idat(2) = me%itolep
            me%idat(3) = me%itolep + me%ntolf - 1
            K = 11
         end if
      else
         MACT(9) = LTXTAK
         me%fdat(J) = me%emax
         me%idat(2) = me%kemax
         me%idat(3) = me%itolep
         me%idat(4) = me%itolep + me%ntolf - 1
         me%fdat(J+1) = F(me%idat(4))
         K = 14
         if (me%kord1i == 6) then
            K = 17
            me%idat(5) = me%idat(4)
            me%fdat(7) = 32.0_wp * abs(me%emax) * me%fdat(J+1)
            me%fdat(J+2) = me%fdat(7)
         end if
         MACT(12) = LTXTAL
         if (me%neptol < 0) then
            MACT(12) = LTXTAM
            me%idat(6) = me%idat(4)
            me%idat(5) = me%idat(4) + 1
            me%fdat(J+2) = F(me%idat(5))
            me%fdat(J+3) = me%fdat(J+1) * me%fdat(J+2)
         end if
      end if
! Set the location for the first part of the message that varies, set
! the error severity, and the index number, print the error and
! return or stop.
      L = MLOC(me%kord1i)
      MACT(6) = L / LOCM
      MACT(2) = (L - MACT(6) * LOCM) / 32
      me%kord1i = mod(L, 32)
      MACT(3) = me%kord1i
      MACT(K) = MERET
      call DMESS(MACT, MTXTAA, me%idat, me%fdat)
      MACT(K) = MENTXT
      go to 2110

    end subroutine divaa
!*************************************************************************

!*************************************************************************
!>
!  This subroutine restores the difference table to its state
!  at the beginning of the current step.  if the integration order
!  was increased, it is reduced. the common array xi is also
!  restored to its state at the beginning of the step. if the
!  stepsize is not being changed, the array v used to compute
!  integration coefficients is restored.
!
!### History
!  * 1987-12-07 DIVABU Krogh   Initial code.

    recursive subroutine divabu(me, f, kord)

    class(diva_class), intent(inout) :: me

    integer, intent(inout) :: kord(*)
    real(wp), intent(inout) :: f(*)

    integer :: i, l, kqq, j, k
    real(wp) :: tpd

    real(wp), parameter :: c0 = 0.0_wp
    real(wp), parameter :: c2 = 2.0_wp

! ********
! begin loop to back up difference tables
! ********
    l = me%ndtf - 1
    do i = 1, me%nte
         kqq = kord(i + 3)
!     equation is not stiff
         if (kqq > 2) then
            if (f(l + kqq) == c0) then
               ! order was increased, and thus must be decreased
               kqq = kqq - 1
               kord(i + 3) = kqq
            end if
         end if
         j = min(kqq, me%ksc)
         me%kqmaxi = max(me%kqmaxi, kqq)
         if (kqq /= 1) f(l + kqq + 1) = 0.0_wp
         ! back up for backward differences
         do k = 1, j
            f(l + k) = f(l + k) - f(l + k + 1)
         end do
         if (kqq > me%ksc) then
            ! back up for modified divided differences
            do k = j+1, kqq
               f(l + k) = (f(l+k) - f(l+k+1)) / me%beta(k)
            end do
         end if
         f(l + kqq + 1) = f(l + kqq + 1) / me%beta(kqq + 1)
         l = l + me%numdt
    end do
! end of loop to back up difference tables

! ********
! back up xi to beginning of the step
! ********
    i = me%ksc + 1
    if (i <= me%iop(11)) then
        tpd = me%xi(1)
        ! check below needed when starting?
        if (tpd /= me%xi(2)) then
            do k = i, me%iop(11)
                me%xi(k - 1) = me%xi(k) - tpd
            end do
            call last_xi()
        end if
    else if (i == me%iop(11) + 1) then
        call last_xi()
    end if
    me%kqicon = -1
    me%icf = me%ne
    me%ics = 1
    me%ldt = 1

    contains

        subroutine last_xi()
            !! set the last XI
            me%xi(me%iop(11)) = c2 * me%xi(me%iop(11) - 1)
            if (me%iop(11) /= 2) me%xi(me%iop(11)) = me%xi(me%iop(11)) - me%xi(me%iop(11) - 2)
        end subroutine last_xi

    end subroutine divabu
!*************************************************************************

!*************************************************************************
!>
!  THIS SUBROUTINE RETURNS THE FOLLOWING DATA FROM COMMON
!
!  * ID(1) = KEMAX  =  INDEX OF EQUATION WITH LARGEST ERROR ESTIMATE
!  * ID(2) = KSTEP  =  CURRENT STEP NUMBER
!  * ID(3) = NUMDT  =  NUMBER OF DIFFERENCES USED FOR EACH EQUATION
!  * ID(4) =           RESERVED FOR FUTURE USE
!  * ID(5) =           RESERVED FOR FUTURE USE
!  * RD(1) = EMAX   =  MAX. RATIO OF ESTIMATED ERROR TO REQUESTED ERROR
!  * RD(2) =           RESERVED FOR FUTURE USE
!  * RD(3) =           RESERVED FOR FUTURE USE
!
!### History
!  * 1987-12-07 DIVACO Krogh   Initial code.

    recursive subroutine divaco(me, id, rd)

    class(diva_class), intent(inout) :: me

    integer, intent(out)  :: id(5) !! `[kemax, kstep, numdt, 0, 0]`
    real(wp), intent(out) :: rd(3) !! `[emax, 0, 0]`

    id = [me%kemax, me%kstep, me%numdt, 0, 0]  ! id(4:5) are reserved
    rd = [me%emax, 0.0_wp, 0.0_wp]       ! rd(2:3) are reserved

    end subroutine divaco
!*************************************************************************

!*************************************************************************
!>
! This subroutine:
!
!  1. Corrects y for equations which are not stiff
!  2. Estimates errors
!  3. Selects integration orders
!  4. Tests if noise limits the precision
!
!### History
!  * 1988-08-25 DIVACR Krogh   Fix bug in relative error test.
!  * 1988-01-15 DIVACR Krogh   Initial code.

    recursive subroutine DIVACR(me, Y, F, KORD, TOL, LGROUP)

      class(diva_class), intent(inout) :: me

      integer :: lgroup(*) !! vector indicating how error tolerances are to be grouped
                           !! (and possibly how integration orders are to be grouped).
      integer :: kord(*)
      real(wp) :: y(*) !! vector of predicted values on entry, and of corrected
                               !! values when the return is made.
      real(wp) :: tol(*) !! vector containing error tolerances (and possibly relative
                                 !! error factors).
      real(wp) :: f(*)

!    KD = VECTOR GIVING ORDERS OF THE DIFFERENTIAL EQUATIONS
!         (IF EQUATIONS HAVE DIFFERENT ORDERS).
!    KQ = VECTOR OF INTEGRATION ORDERS.

      integer L, I, KQL, KQN, KQD, JLGREP, J, K, ILGROR, ITOLOR, JLGROR, IORD, KQLORD, LL

      real(wp), parameter :: CM8 = -8.0_wp
      real(wp), parameter :: CM2 = -2.0_wp
      real(wp), parameter :: CMP5 = -0.5_wp
      real(wp), parameter :: C0 = 0.0_wp
      real(wp), parameter :: CQ3125 = 0.03125_wp
      real(wp), parameter :: CP1 = 0.1_wp
      real(wp), parameter :: CP125 = 0.125_wp
      real(wp), parameter :: CP25 = 0.25_wp
      real(wp), parameter :: CP5 = 0.5_wp
      real(wp), parameter :: CP75 = 0.75_wp
      real(wp), parameter :: CP8 = 0.8_wp
      real(wp), parameter :: CP9375 = 0.9375_wp
      real(wp), parameter :: C1 = 1.0_wp
      real(wp), parameter :: C1P4 = 1.4_wp
      real(wp), parameter :: C2 = 2.0_wp
      real(wp), parameter :: C4 = 4.0_wp
      real(wp), parameter :: C10 = 10.0_wp
      real(wp), parameter :: C20 = 20.0_wp
      real(wp), parameter :: C40 = 40.0_wp
      real(wp), parameter :: C1000 = 1000.0_wp

      real(wp) TPP, E, EI, EPS, ERCOEF, RND, RNOISE, S !HH
      real(wp) TP2, TPS1, TPS2, TPS3, TPS4, TPS5, TPS6, TPS7
      real(wp) REF(4)
      real(wp) EIBND(KDIM-1)
!++  Code for INTEGO is active
      real(wp) TEMPA(4), TEMPAO(4)
!++  End
      equivalence (TPS1,TEMPA(1)), (TPS2,TEMPA(2)), (TPS3,TEMPA(3)),    &
     &   (TPS4, TEMPA(4))
    !  equivalence (G(1, 1), HH)
      integer MACT1(2), MACT2(12)

      ! Parameters for Interface to MESS and DMESS
      integer, parameter :: MERET  =51
      integer, parameter :: METEXT =53
      integer, parameter :: METABL =55

! ********* Error message text ***************
![Last 2 letters of Param. name]  [Text generating message.]
!AA KSTEP=$(I6) T=$(E15.8) H=$(E12.5) LSC=$(I3) $C
!   EIMIN=$(E8.2) EAVE=$G KSC=$(I2) SIGMA($J)=$G $C
!   RQ=$(E11.5)$G$E
!   $
!AB I$HKQ$HLI$HE$HEI$HEPS$HF$H$H$H$H
!   HIGH ORDER PREDICTED DIFFERENCES$HRNOISE$HSTIFF$HBETA$E
      integer, parameter :: LTXTAA = 1
      integer, parameter :: LTXTAB = 1

      character MTXTAA(1) * (104)
      character MTXTAB(1) * (88)
      data MTXTAA/'KSTEP=$(I6) T=$(E15.8) H=$(E12.5) LSC=$(I3) EIMIN=$(E&
     &8.2) EAVE=$G KSC=$(I2) SIGMA($J)=$G RQ=$(E11.5)$G$E'/
      data MTXTAB/'I$HKQ$HLI$HE$HEI$HEPS$HF$H$H$H$HHIGH ORDER PREDICTED$&
     & DIFFERENCES$HRNOISE$HSTIFF$HBETA$E'/
!
      data MACT1 / METEXT, MERET /
! (rr=repeat, t=3/5 for I/E format)  wwddtrr  wwddtrr  wwddtrr
      integer, parameter :: MACT2_0(*) = [METABL, 1, 0, 14, 0400201, 0300202, 0801503, &
          1507501, 1103504, 0901501, 1002501, 1205501]
!         wwddtrr  wwddtrr  wwddtrr  wwddtrr  wwddtrr
!          End of stuff for interface to message processor
!
      data REF(1), REF(2), REF(3), REF(4) / C1, CP9375, CP75, CP5 /
!++ Save data by elements if ~.C.
!++ Of next 20 lines, only the first KDIM-1 are active
      data EIBND(1) / 0.1_wp /
      data EIBND(2) / 0.1_wp /
      data EIBND(3) / 0.14_wp /
      data EIBND(4) / 0.19_wp /
      data EIBND(5) / 0.26_wp /
      data EIBND(6) / 0.36_wp /
      data EIBND(7) / 0.50_wp /
      data EIBND(8) / 0.69_wp /
      data EIBND(9) / 0.94_wp /
      data EIBND(10) / C1 /
      data EIBND(11) / C1 /
      data EIBND(12) / C1 /
      data EIBND(13) / C1 /
      data EIBND(14) / C1 /
      data EIBND(15) / C1 /
      data EIBND(16) / C1 /
      data EIBND(17) / C1 /
      data EIBND(18) / C1 /
      data EIBND(19) / C1 /
!     data EIBND(20) / C1 /
!
! ********
! START OF CODE
! ********
      ! message action templates (set on each call: no saved state)
      MACT2 = MACT2_0
      L = me%ndtf - 1
      if (me%ics /= 1) L = L + (me%ics - 1) * me%numdt
      do 3340 I = me%ics, me%icf
         if (me%nkdko /= 0) me%kordi = KORD(me%nkdko + I - 1)
         me%iy = me%iy + abs(me%kordi)
         KQL = KORD(I + 3)
         KQN = abs(KQL)
         KQD = max(2, KQN)
! ********
! OBTAIN ERROR TOLERANCE SPECIFIED BY THE USER
! ********
         if (I <= me%ilgrep) then
            if (KQL < 0) go to 2600
            if (KQL == 0) go to 3310
            go to 2610
         end if
         me%itolep = abs(me%itolep) + 1
         EPS = TOL(me%itolep)
         me%ilgrep = LGROUP(me%itolep)
!   TEST IF SIMPLE ABSOLUTE ERROR TEST IS BEING USED
         if (me%ilgrep > 0) go to 2580
         JLGREP = me%ilgrep
!     GET OLD RELATIVE ERROR FACTOR
         TPS6 = TOL(me%itolep + 1)
         me%ilgrep = LGROUP(me%itolep + 1)
         me%itolep = -me%itolep - 1
!
         if (JLGREP + 1 < 0) go to 2540
         if (JLGREP + 1 == 0) go to 2570
!   NO CHECK ON THE ERROR ESTIMATE IS TO BE MADE
    2510 if (EPS + C1 == 0) go to 2590
!   ERROR TOLERANCE IS SPECIFIED IMPROPERLY
 2520    me%kemax = I
         me%neptol = me%itolep
         me%linc = -3
         me%erep = -abs(me%erep)
         return
!   COMPUTE NEW RELATIVE ERROR FACTOR
 2540    continue
         TPS1 = C0
         do 2550 J = I, me%ilgrep
            TPS1 = TPS1 + abs(F(J))
 2550       continue
         TPS1 = abs(me%g(1,1)) * TPS1 / dble(me%ilgrep - I + 1)
         if (me%lsc <= 2) go to 2560
!     ON FIRST 3 STEPS INCREASE TPS6 WHEN COMPUTING REL. ERROR FACTOR
         TPS6 = max(C4 * TPS1, TPS6)
!     ON 1-ST TIME THROUGH THE FIRST STEP, REL. ERR. FAC. IS NOT STORED
         if (me%lsc == 7) go to 2570
 2560    continue
         TPS6 = max(TPS1, TPS6)
!   STORE NEW RELATIVE ERROR FACTOR
         TOL(-me%itolep) = TPS6 * REF(-JLGREP - 1)
!   COMPUTE ABSOLUTE ERROR TOLERANCE
 2570    EPS = EPS * TPS6
 2580    if (EPS <= C0) go to 2520
    2590 if (KQL == 0) go to 3330
         if (KQL > 0) go to 2610
! END OF OBTAINING ERROR TOLERANCE
! ********
! OBTAIN INFORMATION USED FOR ERROR ESTIMATION, ORDER SELECTION, ETC.
! ********
! EQUATION IS STIFF
 2600    continue
!
! EQUATION IS NOT STIFF
 2610    TPP = F(I) - F(L + 1)
         TPS3 = TPP
         TPS4 = TPP - F(L + KQD + 1)
         TPS2 = TPP + F(L + KQD)
         TPS1 = TPP + F(L + KQD - 1)
         E = abs(TPS3) + abs(TPS4)
         RND = E
         EI = E + abs(TPS2)
         ERCOEF = abs(me%gs(KQN + 1)) / EPS
         if (KQL >= 4) go to 2710
!   TEST IF STARTING OR IF INTEGRATION ORDER IS ONE
         if (me%lsc <= 2) then
            if (KQL < 2) go to 2660
            go to 2710
         end if
! ********
! LOGIC ASSOCIATED WITH STARTING THE INTEGRATION
! ********
         TPS4 = C0
         if (me%lsc < 4) go to 2650
         if (me%lsc == 4) go to 2640
! FIRST STEP
 2620    E = E * CQ3125
         TPS3 = C0
         F(L + 4) = C0
         S = C0
!   TEST IF FIRST TIME THROUGH THE FIRST STEP
         if (me%lsc == 7) go to 2690
!   COMPUTE S=ESTIMATE OF H * EIGENVALUE OF JACOBIAN = 2*(F(A)-F(B))/
!   (F(B)-F(C)) WHERE F(A)=CURRENT F(I), AND F(B) AND F(C) PRECEDING
!   VALUES OR ESTIMATES OF F(I)
         TPP = F(I) - F(L + 5)
         TPS4 = TPP
         E = C2 * abs(TPS4)
         if (S /= C0) S = (TPS4 + TPS4) / S
         if (S + CP125 >= 0) go to 2700
!     SET LDT=-5  TO INDICATE POSSIBLE PROBLEMS DUE TO INSTABILITY
 2630    me%ldt = -5
         go to 2690
!   ADJUST CORRECTION MADE ON SECOND STEP
 2640    TPP = CP8 * TPP
!   ADJUST ESTIMATED ERRORS ON SECOND AND THIRD STEPS
 2650    E = abs(TPS3)
         RND = C4 * E
         go to 2710
! END OF SPECIAL LOGIC FOR STARTING
! ********
! INTEGRATION ORDER =1 IS TREATED AS A SPECIAL CASE
! ********
 2660    TPP = TPP + F(L + 2)
         if (me%beta(2) >= C1P4) EI = EI * C1000
!   ESTIMATE NEW VALUE FOR S
         S = F(L + 4)
         if (S == C0) go to 2680
         S = max(CM8, C2 * me%beta(2) * (TPS1 - TPS2 - F(L + 5)) / S)
         if (S >= CMP5) go to 2670
!   MODIFY TPP (TO GET BETTER STABILITY CHARACTERISTICS)
         TPP = TPP * max(CP25, (CM2 - C2 * S) / (S * S))
 2670    TPS4 = TPS4 * abs(S)
 2680    E = CP25 * (E + abs(TPS4))
         EI = EI + abs(TPS4 * S)
!     STORE INFORMATION REQUIRED TO ESTIMATE S ON NEXT STEP
 2690    F(L + 4) = TPP
 2700    F(L + 5) = F(I)
! END OF SPECIAL CODE FOR INTEGRATION ORDER =1
! ********
! CODE FOR NOISE TEST AND GETTING ERROR ESTIMATE
! ********
 2710    E = E * ERCOEF
         RNOISE = C0
         if (EPS < C0) go to 2810
         TPS5 = abs(F(L + 2)) + abs(F(I))
         if (TPS5 == C0) go to 2760
 2720    RNOISE = RND / TPS5
         if (RNOISE > me%rbq(KQD)) then
            if (RNOISE < C1) go to 2760
            go to 2750
         end if
!   NOISE IS APPARENTLY SLOWING CONVERGENCE OF THE DIFFERENCES
!     REDUCE EI
         EI = RND
         TPS5 = abs(EEPS2 * Y(me%iy - 1)) / EPS
         if (TPS5 < abs(E)) then
            if (me%lsc <= 0) go to 2730
            go to 2760
         end if
         E = TPS5
         RNOISE = C0
 2730    E = -abs(E)
         if (me%eimin > CP1) EI = (C10 * me%eimin) * EI
!     COMPUTE REDUCTION TO BE MADE IN EI
         if (RNOISE > (C20 * me%rbq(KQD))) go to 2760
         K = -6 - me%lsc
 2740    if (K <= 0) go to 2760
!     REDUCE EI WHEN NOISE APPARENTLY LIMITS PRECISION
         K = K - 1
         EI = CP5 * EI
         if (EI > me%eimin) go to 2740
         go to 2760
 2750    TPS4 = 1.1_wp * RND
         TPS3 = RND
 2760    continue
!   TEST FOR STIFFNESS GOES HERE WHEN IMPLEMENTED
! *       INGREDIENTS OF TEST MAY INCLUDE --
! *       RNOISE, WHETHER (ABS(TPS4)>ABS(TPS3)),
! *       WHETHER EMAX IS INCREASING, RESULT OF TEST ON
! *       PREVIOUS STEPS, ETC.
!
! ********
! COMPUTE ERROR ESTIMATES AND INFORMATION FOR SELECTING THE STEPSIZE
! ********
         if (E >= abs(me%emax)) go to 2770
         if (-E <= abs(me%emax)) go to 2780
         me%snoise = RNOISE
         me%dnoise = RND
         me%noiseq = KQD
!   STORE PARAMETERS ASSOCIATED WITH LARGEST VALUE OF E
 2770    me%emax = E
         me%kemax = I
         me%neptol = me%itolep
!   DETERMINE HOW MUCH STEPSIZE CAN BE INCREASED
 2780    EI = EI * ERCOEF * me%sigma(KQD)
         me%eimax = max(me%eimax, EI)
         if (me%linc <= 0) go to 2810
         K = 0
 2790    if (EI >= min(me%eimin, EIBND(KQN))) go to 2800
         K = K + 1
         if (K == me%linc) go to 2810
         EI = EI * me%sigma(KQD)
         go to 2790
 2800    me%linc = K
! END OF COMPUTING ERROR ESTIMATES
 2810    continue
!++  Code for INTEGO | ERRSTO is active
         if (me%iop(19) == 0) go to 3090
!.********
!.EQUATIONS ARE GROUPED TO USE SAME INTEGRATION METHOD (OPTIONAL)
!.********
!++  Code for INTEGO is active
         if (I > 1) then
            if (I <= ILGROR) go to 2900
            go to 2830
         end if
         ITOLOR = me%iop(19)
 2830    JLGROR = KORD(ITOLOR)
         ITOLOR = ITOLOR + 1
         if (JLGROR > 0) go to 2870
         ILGROR = KORD(ITOLOR)
         ITOLOR = ITOLOR + 1
         if (JLGROR + 1 == 0) go to 2850
         if (JLGROR + 1 > 0) go to 2890
    2840 if (JLGROR < -2) then
            if (KQD + JLGROR >= 0) go to 2880
         end if
!.INITIALIZE FOR ACCUMULATING VARIABLES USED IN ORDER SELECTION
 2850    IORD = I
         KQLORD = KQL
         do 2860 K = 1, 4
 2860       TEMPAO(K) = abs(TEMPA(K))
         go to 2930
!.ORDERS IN CURRENT GROUP CAN BE DIFFERENT
 2870    ILGROR = JLGROR
         go to 3090
!.ORDER IS NOT GOING TO BE CHANGED
 2880    JLGROR = 0
    2890 if (KQL < 0) go to 3240
         go to 3270
!.TAKE ACTION FOR EQUATION WHICH IS NOT THE FIRST IN THE GROUP
    2900 if (JLGROR == 0) go to 2890
         if (JLGROR > 0) go to 3090
!.ACCUMULATE VARIABLES USED IN ORDER SELECTION
 2910    do 2920 K = 1, 4
 2920       TEMPAO(K) = TEMPAO(K) + abs(TEMPA(K))
!.    TEST IF THIS IS LAST EQUATION IN THE GROUP
    2930 if (I /= ILGROR) then
            if (KQL < 0) go to 3310
            go to 3290
         end if
!.SET UP TO GO SELECT INTEGRATION ORDER
         KQL = 0
         do 2940 K = 1, 4
 2940       TEMPA(K) = TEMPAO(K)
         go to 3090
!.INTEGRATION ORDER HAS BEEN SELECTED
!++  Code for INTEGO | STIFF is active
 2950    continue
!++  Code for INTEGO is active
         KQL = KQLORD
         if (KQN == abs(KQL)) go to 2980
         if (KQN > abs(KQL)) go to 3020
!.  TEST IF ORDER CAN BE DECREASED
    2960 if (JLGROR >= -2) then
            if (KQL < 0) go to 3010
            go to 3040
         end if
!.    INTEGRATION ORDER WAS SELECTED OUTSIDE PERMITTED RANGE
 2970    KQN = abs(KQL)
!.    INTEGRATION ORDER IS NOT GOING TO BE CHANGED
    2980 if ((KQL /= 1) .or. (me%lsc > 0)) then
            if (KQL < 0) go to 3030
            go to 3040
         end if
!.    SET  4-TH ENTRY IN DIFFERENCE TABLES SO THAT STANDARD ADAMS
!.    METHOD IS USED WHEN KQL=1
 2990    do 3000 K = IORD, I
 3000       F(me%ndtf + K*me%numdt - me%numdt + 3) = C0
         go to 3270
!.  ORDER FOR STIFF EQUATION WAS REDUCED
 3010    continue
!c.  TEST IF ORDER CAN BE INCREASED
!++  Code for INTEGO is active
 3020    if (JLGROR == -2) go to 2970
!c.  STORE RESULTS FOR STIFF EQUATIONS
!++  Code for INTEGO is active
 3030    continue
!c.  STORE RESULTS FOR EQUATIONS WHICH ARE NOT STIFF
!++  Code for INTEGO is active
 3040    LL = me%ndtf + me%numdt * IORD - me%numdt
         do 3080 J = IORD, I
            KORD(J + 3) = KQN
            if (KQN == KQL) go to 3070
            if (KQN > KQL) go to 3060
 3050       F(LL + KQD - 1) = F(LL + KQD - 1) + (F(J) - F(LL))
            go to 3080
 3060       F(LL + KQN) = F(LL + KQD)
 3070       F(LL + KQD) = C0
 3080       LL = LL + me%numdt
         if (KQN == 1) go to 2990
         go to 3270
!++  End
!.********
!.SELECT INTEGRATION ORDER
!.********
 3090    if (me%lsc <= 0) go to 3120
!. SPECIAL ORDER SELECTION WHEN STARTING
         if (me%lsc < 3) go to 3110
         if (me%lsc == 3) go to 3210
    3100 if (me%lsc == 5) then
            if (S + 0.125_wp < 0) go to 3160
            go to 3130
         end if
         if (me%lsc <= 6) go to 3130
         go to 3210
 3110    if (C40 * min(abs(TPS4), abs(TPS3)) > abs(TPS2)) then
            if (EPS /= -C1) me%lsc = 2
         end if
         if (abs(TPS4) < abs(TPS3)) then
            if (C4 * abs(TPS4) <= abs(TPS2)) go to 3130
            go to 3210
         end if
!.  CHECK IF ORDER CAN BE INCREASED OR SHOULD BE DECREASED
 3120    TPS5 = me%robnd * abs(TPS4)
         TPS6 = me%robnd * (TPS5 + abs(TPS3))
         TPS7 = abs(TPS1) + abs(TPS2)
         if (TPS5 >= abs(TPS3)) go to 3140
         if (TPS6 >= TPS7) go to 3210
 3130    if (KQN >= me%maxkqi) go to 3210
!.    INCREASE THE INTEGRATION ORDER
         KQN = KQN + 1
!++  Code for INTEGO | STIFF is active
         if (KQL < 0) go to 3230
         if (KQL == 0) go to 2950
         go to 3250
!.  CHECK IF ORDER SHOULD BE DECREASED
 3140    if (TPS6 < TPS7) go to 3210
         if (TPS5 < abs(TPS3 - TPS4)) go to 3210
         if ((TPS3==TPS4) .and. (me%lsc<=0)) go to 3210
         if (KQN < 2) go to 3210
         if (KQN > 2) go to 3180
 3160    KQN = 1
!++  Code for INTEGO | STIFF is active
         if (KQL < 0) go to 3220
         if (KQL == 0) go to 2950
!++  End
!.    WHEN ORDER IS REDUCED TO 1 WITH ADAMS METHOD SET F(L+4)=0
 3170    F(L + 4) = C0
         go to 3260
!.    DECREASE THE INTEGRATION ORDER
 3180    KQN = KQN - 1
!++  Code for INTEGO | STIFF is active
         if (KQL < 0) go to 3220
         if (KQL == 0) go to 2950
!++  End
 3200    F(L+KQD) = F(L+KQD) + TPP
         go to 3260
!   NO CHANGE IN INTEGRATION ORDER IS BEING MADE
 3210    continue
!++  Code for INTEGO is active
         if (KQL < 0) go to 3240
         if (KQL == 0) go to 2950
         go to 3270
! END OF SELECTING INTEGRATION ORDER
! ********
! COMPUTE MAXIMUM INTEGRATION ORDERS AND SET NEW ONES (IF ANY)
! ********
! EQUATION IS STIFF
!     ORDER WAS DECREASED
!++  Code for INTEGO | STIFF is active
 3220    continue
!c.    ORDER WAS INCREASED
!++  Code for INTEGO |  STIFF  is active
 3230    continue
!++  Code for STIFF |  INTEGO is active
 3240    continue
! EQUATION IS NOT STIFF
!     ORDER INCREASED
 3250    F(L + KQN + 1) = -F(L + KQD + 1)
         if (me%lsc > 0) F(L + KQN + 1) = F(L + 1) - F(I)
!     ORDER CHANGED
 3260    KORD(I + 3) = KQN
 3270    me%kqmaxi = max(KQN, me%kqmaxi)
         if (EPS > C0) me%kqmaxs = max(KQN, me%kqmaxs)
         F(L + KQD + 1) = C0
 3290    continue
         if (KQN > me%kis) go to 3310
!.********
!.DETERMINE IF TIME TO STORE SOLUTION (OPTIONAL)
!.********
         if (me%kis >= 1000) then
            TP2 = max(1.5_wp, dble(KQN) * C2 ** (1001 - me%kis)) * abs(TPS4)
 3295       if (TP2 > abs(F(L+KQN))) then
               if (KQN <= KQL) then
                  KQN = KQN - 1
                  if (KQN > 1) go to 3295
                  KQN = 1
               end if
            end if
            KORD(I+3) = KQN
            if (I == 1) me%lkqmax = 0
            me%lkqmax = max(KQN, me%lkqmax)
            me%kqmaxi = me%lkqmax
            if (me%kis == 1000) then
               if (I == me%kemax) me%emax = dble(8 + KQN**2) * abs(me%emax)
               go to 3325
            end if
!++  Code for DUMP is active
         else if ((E /= C0) .and. (EPS > C0)) then
            if (me%iop(9) > 0) then
               if (abs(E)*dble(me%kis-KQN+2)**(KQN+1) <= 1.0e-2_wp) go to 3310
            end if
 3300       me%kis = -1
!++  End
         end if
 3310    continue
! ********
! CORRECT
! ********
         do 3320 K = 1, me%kordi
!++  Code for ~{p,x} is active
            Y(me%iy - K) = Y(me%iy - K) + me%g(KQL + 1, K) * TPP
 3320    continue
! END OF CORRECTING
 3325 continue
!++  Code for OUTPUT is active
      if (me%iop(10) > 0) then
         if (I == 1) then
            me%idat(1) = me%kstep
            me%idat(2) = me%lsc
            me%idat(3) = me%ksc
            me%idat(4) = me%iop(11)
            me%fdat(1) = me%tn
            me%fdat(2) = me%g(1,1)
            me%fdat(3) = me%eimin
            me%fdat(4) = me%eave
            me%fdat(5) = me%sigma(me%iop(11))
            me%fdat(6) = me%robnd
            MACT2(3) = me%nte
            call DMESS(MACT1, MTXTAA, me%idat, me%fdat)
            me%koutko = me%noutko
         end if
         if (me%koutko /= 0) then
            if (KORD(me%koutko) > 0) then
               if (I < KORD(me%koutko)) go to 3328
               me%koutko = me%koutko + 1
            else
               if (I >= abs(KORD(me%koutko))) me%koutko = me%koutko + 1
            end if
         end if
         me%idat(1) = I
         me%idat(2) = KQL
         me%idat(3) = me%linc
         me%fdat(1) = E
         me%fdat(2) = EI
         me%fdat(3) = EPS
         me%fdat(4) = F(I)
         me%fdat(5) = TPS1
         me%fdat(6) = TPS2
         me%fdat(7) = TPS3
         me%fdat(8) = TPS4
         me%fdat(9) = RNOISE
         me%fdat(10) = 0.0_wp
         if (KQL == 1) me%fdat(10) = S
         me%fdat(11) = me%beta(KQD)
         call DMESS(MACT2, MTXTAB, me%idat, me%fdat)
 3328    if (I == me%nte) me%iop(10) = me%iop(10) - 1
      end if
!++  End
 3330    L = L + me%numdt
 3340    continue
      return
    end subroutine divacr
!*************************************************************************

!*************************************************************************
!>
! SUBROUTINE TO COMPUTE COEFFICIENTS REQUIRED FOR INTEGRATING
! ORDINARY DIFFERENTIAL EQUATIONS
!
!### History
!  * 1988-05-20 DIVAHC Krogh   Initial code.

    recursive subroutine divahc(me)

    class(diva_class), intent(inout) :: me

    integer :: k, n, j
    real(wp) :: tp1, tp2, temp, tp

    real(wp), parameter :: c0     = 0.0_wp
    real(wp), parameter :: cp1    = 0.1_wp
    real(wp), parameter :: crbqi  = 0.421875_wp
    real(wp), parameter :: cp5    = 0.5_wp
    real(wp), parameter :: cp5625 = 0.5625_wp
    real(wp), parameter :: c1     = 1.0_wp
    real(wp), parameter :: c1p125 = 1.125_wp

    real(wp), parameter :: b(kdim+maxord) = [( 1.0_wp / real(k*(k+1), wp), k = 1, kdim+maxord )] !! `b(k) = 1/(k*(k+1))`

    ! set step number of method
    me%iop(11) = min(me%kqmaxi + 1, kdim)

    if (me%kqicon < 0) then
        ! ********
        ! stepsize just changed: set constants depending on new stepsize
        ! ********
        me%kqmxil = me%kqmaxi
        tp1 = me%g(1,1)
        me%hc_gg(1) = tp1 * tp1
        me%g(1, 2) = me%hc_gg(1) * cp5
        do k = 3, me%maxint
            me%hc_gg(k - 1) = me%g(1, k - 1) * tp1
            me%g(1, k) = me%hc_gg(k - 1) / real(k, wp)
        end do
        ! set constants indicating step change
        me%kqicon = 0
        me%kqmxip = 1
        me%ksc = 1
        if (me%lsc >= 7) then
            ! special set-up of constants on the very first step
            me%hincc = c1p125
            me%lincd = 6
            me%lincq = 12
            if (.not. (me%hinc > c0)) then
                me%lincd = -2
                me%linc = -2
                me%robnd = c1
            end if
            me%sigma(1) = 1.0_wp
            me%beta(1) = c1
            do n = 1, me%iop(11)
                me%xi(n) = tp1
                me%alpha(n) = c1
                me%beta(n + 1) = c1
                me%sigma(n + 1) = real(n + 1, wp) * me%sigma(n) * me%hincc
            end do
            temp = eeps16
            me%rbq(1) = c1
            me%rbq(2) = cp1
            tp = crbqi
            ! in the loop below rbq(k) is computed to be
            ! approximately (3/4 ** ((k-1) ** 2 - 1) / 10
            ! .5625 = (3/4) ** 2    tp = (3/4) ** (2*k -3)
            do k = 3, kdim
                temp = temp + temp
                me%rbq(k) = max(temp, me%rbq(k - 1) * tp)
                tp = tp * cp5625
            end do
        else
            ! set-up after the first step
            tp2 = me%xi(1)
            me%xi(1) = tp1
            me%beta(2) = tp1 / tp2
            k = 2
            if (.not. (me%hincc == me%hinc) .and. me%lsc == 0 .and. &
                (me%kstep - me%ksstrt - me%kqmaxs) >= 10) then
                me%hincc = c1
                me%lincd = 0
                do
                    me%lincd = me%lincd + 1
                    me%hincc = me%hincc * me%hinc
                    if (.not. (me%hincc < 2.0_wp)) exit
                end do
                me%linc = (me%linc * (me%lincd + me%lincd)) / me%lincq
                me%lincq = me%lincd + me%lincd
                me%hincc = me%hinc
            end if
            call changing_parameters()
        end if
    else
        if (me%kqmaxi > me%kqmxil) then
            ! integration order was increased -- get new v's
            me%kqmxil = me%kqmaxi
            me%kqmxip = me%kqmxil + me%maxint
            k = me%kqmxip
            me%v(k) = b(k)
            if (me%kqicon /= 1) then
                do n = 2, me%kqicon
                    k = k - 1
                    me%v(k) = me%v(k) - me%alpha(n) * me%v(k + 1)
                end do
            end if
        else
            me%iop(11) = max(me%iop(11), me%kqmxil+1)
        end if
        if (me%iop(11) > me%ksc) then
            ! compute parameters which are still changing as a
            ! result of a change in the stepsize
            tp2 = me%xi(me%ksc)
            ! update constant step counter
            me%ksc = me%ksc + 1
            k = me%ksc
            me%beta(k) = c1
            call changing_parameters()
        end if
    end if

    if (me%kqicon >= me%kqmxip) return

    ! ********
    ! compute integration coefficients which are still changing
    ! ********
    me%kqmxil = max(me%kqmaxi, me%kqmxil)
    me%kqmxip = me%kqmxil + me%maxint
    j = me%kqmxip - me%kqicon
    n = me%kqicon + 1
    me%kqicon = n
    if (n == 1) then
        ! initialize v and w
        do k = 1, j
            me%v(k) = b(k)
            me%hc_w(k) = me%v(k)
        end do
    else
        if (n == kdim) return
        ! update v and initialize w
        do k = 1, j
            me%v(k) = me%v(k) - me%alpha(n) * me%v(k + 1)
            me%hc_w(k) = me%v(k)
        end do
    end if
    do
        ! store integration coefficients
        me%g(n + 1, 1) = me%g(1,1) * me%hc_w(1)
        me%gs(n + 1) = me%g(n + 1, 1) - me%g(n, 1)
        if (me%maxint >= 2) me%g(n + 1, 2) = me%hc_gg(1) * me%hc_w(2)
        n = n + 1
        if (n > me%kqmxil) exit
        ! inner loop for computing integration coefficients
        j = j - 1
        do k = 1, j
            me%hc_w(k) = me%hc_w(k) - me%alpha(n) * me%hc_w(k + 1)
        end do
    end do

    contains

        subroutine changing_parameters()
            !! loop to compute new values of the parameters, from `k`, `tp2`
            temp = me%hincc
            do n = k, me%iop(11)
                tp1 = tp2 + me%g(1,1)
                tp2 = me%xi(n)
                me%xi(n) = tp1
                me%alpha(n) = me%g(1,1) / tp1
                me%beta(n + 1) = me%beta(n) * (tp1 / tp2)
                temp = max(temp, real(n, wp) * (me%alpha(n) * me%hincc))
                me%sigma(n) = me%sigma(n - 1) * temp
            end do
            if (me%iop(11) /= kdim) me%xi(me%iop(11) + 1) = tp2 + me%g(1,1)
        end subroutine changing_parameters

    end subroutine divahc
!*************************************************************************

!*************************************************************************
!>
!  SUBROUTINE TO DO INTERPOLATION FOR VARIABLE ORDER INTEG. ROUTINE
!
!### History
!  * 1988-01-14 DIVAIN Krogh   Initial code.

    recursive subroutine divain(me, t, y, f, kord)

    class(diva_class), intent(inout) :: me
    real(wp), intent(in) :: t(*) !! `t(1)` is the value of the independent variable
                                 !! at which values are wanted, `t(2)` is the largest
                                 !! distance from `tn` allowed for extrapolation.
    real(wp), intent(inout) :: y(*) !! interpolated values are returned here, in the
                                    !! same order as the solution in DIVA.
    real(wp), intent(inout) :: f(*) !! the DIVA work array; interpolated derivatives
                                    !! are returned in `f(1:nte)`.
    integer, intent(in) :: kord(*)  !! the DIVA `kord` array.

    integer :: i, ici, idt, interp, integ, iy, iyi, iyn, iyni, j, k, kk, &
               kqmxi, kqmxs, kqq, l, n
    real(wp) :: c(kdim+maxord-1)   !! interpolation coefficients
    real(wp) :: eta(kdim), gamma(kdim)
    real(wp) :: tp1, hi, xp1

    real(wp), parameter :: c0 = 0.0_wp
    real(wp), parameter :: c1 = 1.0_wp
    real(wp), parameter :: c2 = 2.0_wp

    ! for error messages
    integer :: idat(1)
    real(wp) :: fdat(6)
    integer, parameter :: mentxt = 23
    integer, parameter :: meret  = 51
    integer, parameter :: meemes = 52
    integer, parameter :: metext = 53
    integer, parameter :: ltxtaa =  1
    integer, parameter :: ltxtab =  9
    integer, parameter :: ltxtac = 41
    integer, parameter :: ltxtad = 94
    character(len=154), parameter :: mtxtaa(1) = [ &
        'DIVAIN$BInterpolating at T(1)=$F with $BTN=$F, T(2)=$F and H=$F.  T(1) mu&
        &st be in [$F, $F].$Einternal variable LDT = $I.  Interpolation not allowed now.$E']

    ! ********
    ! check the state of the difference table
    ! ********
    l = me%ldt
    if (l < -2) then
        ! interpolation is not allowed now (just after predicting)
        idat(1) = me%ldt
        fdat(1) = t(1)
        call dmess([meemes, 68, 11, 0, mentxt, ltxtad, metext, meret], mtxtaa, idat, fdat)
        return
    end if

    if (l == 0 .or. l == -2) then
        ! update the difference tables to the end of the current step
        k = me%ndtf
        do i = 1, me%nte
            kqq = kord(i + 3)
            if (kqq > 0) then
                tp1 = f(i) - f(k)
                n = k + max(abs(kqq), 2)
                do j = k, n
                    f(j) = f(j) + tp1
                end do
            end if
            k = k + me%numdt
        end do
        me%ldt = 1
        if (l /= 0) return  ! only the update was wanted
    end if

    ! ********
    ! compute the coefficients
    ! ********
    interp = 0
    hi = t(1) - me%tn
    gamma(1) = hi / me%xi(1)
    if (gamma(1) == 0) then
        interp = 2 - me%kqmaxi
    else if (gamma(1) > 0) then
        if (gamma(1) > c2) call range_warning()
    else if (.not. (gamma(1) >= -c1)) then
        interp = 1
        if (.not. (abs(hi) <= abs(t(2)))) call range_warning()
    end if
    kqmxi = me%kqmaxi + interp - 1
    kqmxs = kqmxi
    do n = 2, kqmxs
        gamma(n) = (hi + me%xi(n-1)) / me%xi(n)
    end do

    integ = me%maxint
    if (integ < 0) return
    if (integ > 0) then
        ! coefficients for the highest order integral
        do n = 1, integ
            c(n) = hi / real(n, wp)
        end do
        i = integ + 1
        integ = integ + kqmxi
        do n = i, integ
            c(n) = c(n - 1) * (real(n - me%maxint, wp) / real(n, wp))
        end do
        do n = 1, kqmxi
            eta(n) = hi / me%xi(n)
        end do
        i = integ
        do
            j = integ
            integ = j - 1
            if (integ <= me%maxint) exit
            do n = j, i
                c(n) = eta(n - integ) * c(n) + c(n - 1)
            end do
        end do
        do n = j, i
            c(n) = eta(n - integ) * c(n)
        end do
        ici = integ - 1
    else
        call derivative_coefficients()
    end if

    ! ********
    ! interpolate: integ is the number of integrals of the derivative
    ! (integ = 0 gives the derivatives)
    ! ********
    do
        iy = 1
        iyni = me%nyny + ici - 1
        idt = me%ndtf
        do i = 1, me%nte
            if (me%nkdko /= 0) me%kordi = kord(me%nkdko + i - 1)
            iy = iy + abs(me%kordi)
            kqq = kord(i + 3)
            if (kqq > 0 .and. (integ == 0 .or. me%kordi >= integ)) then
                k = max(abs(kqq) + interp, 2)
                iyi = iy - integ
                iyn = iyi + iyni
                xp1 = c0
                do j = k + ici, ici + 1, -1
                    xp1 = xp1 + c(j) * f(idt - ici - 1 + j)
                end do
                if (integ == 0) then
                    f(i) = xp1
                else
                    do kk = ici, 1, -1
                        xp1 = c(kk) * (xp1 + y(iyn))
                        iyn = iyn - 1
                    end do
                    y(iyi) = xp1 + y(iyn)
                end if
            end if
            idt = idt + me%numdt
        end do
        integ = integ - 1
        if (integ < 0) exit
        if (integ == 0) then
            call derivative_coefficients()
        else
            ! coefficients for the next lower integral
            do n = 1, kqmxi
                c(integ + n) = gamma(n) * c(integ + n - 1) - eta(n) * c(integ + n)
            end do
            ici = integ - 1
        end if
    end do

    contains

        subroutine derivative_coefficients()
            !! coefficients for interpolating the derivatives
            c(1) = c1
            ici = 0
            do n = 1, kqmxs
                c(n + 1) = gamma(n) * c(n)
            end do
        end subroutine derivative_coefficients

        subroutine range_warning()
            !! warning: `t(1)` is outside the range where interpolation is reasonable
            idat(1) = 0
            fdat(1) = t(1)
            fdat(2) = me%tn
            fdat(3) = t(2)
            fdat(4) = me%xi(1)
            fdat(5) = me%tn - t(2)
            fdat(6) = me%tn + c2 * me%xi(1)
            if (me%xi(1) < 0) then
                fdat(5) = fdat(6)
                fdat(6) = me%tn - t(2)
            end if
            call dmess([meemes, 28, 1, 0, mentxt, ltxtac, metext, meret], mtxtaa, idat, fdat)
        end subroutine range_warning

    end subroutine divain
!*************************************************************************

!*************************************************************************
!>
!  SUBROUTINE TO SET UP OPTIONS FOR DIFFERENTIAL EQUATION PACKAGE DIVA
!
!### History
!  * 1987-12-07 DIVAOP Krogh   Initial code.

    recursive subroutine divaop(me, iopt, fopt)

    class(diva_class), intent(inout) :: me
    integer, intent(inout) :: iopt(*)   !! the options (see DIVA). When `iopt(1) = 1111`,
                                        !! `iopt(2)` is set to the last index used in
                                        !! `iopt` on the previous call.
    real(wp), intent(in) :: fopt(*)     !! floating point data for the options

    integer :: i, ia, j, k, multj

    real(wp), parameter :: c0     = 0.0_wp
    real(wp), parameter :: cp25   = 0.25_wp
    real(wp), parameter :: cp3    = 0.3_wp
    real(wp), parameter :: cp5    = 0.5_wp
    real(wp), parameter :: cp875  = 0.875_wp
    real(wp), parameter :: cp9    = 0.9_wp
    real(wp), parameter :: c1     = 1.0_wp
    real(wp), parameter :: c1p125 = 1.125_wp
    real(wp), parameter :: c2     = 2.0_wp
    real(wp), parameter :: c4     = 4.0_wp

    !> number of entries in `iopt` used by each option
    !! (the option number and its extra parameters)
    integer, parameter :: incop(22) = [1, 3, 2, 2, 2, 2, 2, 1, 2, 3, 1, 2, &
                                       1, 1, 1, 3, 2, 2, 2, 2, 2, 2]

    ! for error messages
    integer, parameter :: meret  = 51
    integer, parameter :: meemes = 52
    integer, parameter :: meivec = 57
    integer, parameter :: ltxtaa =  1
    integer, parameter :: ltxtab =  9
    integer, parameter :: ltxtac = 49
    character(len=76), parameter :: mtxtaa(1) = [ &
        'DIVAOP$BError in IOPT() specifications: IOPT =$EHMIN = $F is > HMAX = $F.$E']

    multj = 1
    k = 1
    do
        i = iopt(k)
        ia = abs(i)

        if (ia > 21) then
            if (ia /= 1111) then
                ia = 1
                call option_error()
                return
            end if
            if (i < 0) then
                ! -1111: following options are negated
                multj = -1
                k = k + 1
                cycle
            end if
            ! 1111: initialize for starting a new integration
            iopt(2) = me%liopt
            me%iop(3:23) = me%iopts(3:23)
            me%ksout = me%iopts(4)
            me%kmark = 1 - me%iopts(1)
            me%kordi = me%iopts(17)
            me%nkdko = max(-me%kordi, 0)
            me%iopst = me%iopts(22)
            me%ngtot = me%iopts(7) + max(me%iopts(6), 0)
            if (me%iopts(12) == 0) then
                call stepsize_nominal()
                me%kqicon = -1
                me%hmaxp9 = me%hmax * cp9
            end if
            return
        end if

        if (i == 0) exit  ! end of the options

        if (i < 0) then
            ! set a nominal value
            me%iopts(ia) = 0
            select case (ia)
            case (1)
            case (2)
                ! set all options to their nominal values
                ia = 1
                me%iopts(1) = 0
                me%iopts(3:22) = 0
                me%iop(3:22) = 0
                me%iopts(4) = 500000
                me%iop(4) = me%iopts(4)
                me%iopts(17) = 1
                me%tolg = 0.0_wp
                me%ngtot = me%iopts(7) + max(me%iopts(6), 0)
                call stepsize_nominal()
                me%kqicon = -1
                me%hmaxp9 = me%hmax * cp9
            case (12)
                call stepsize_nominal()
                me%kqicon = -1
                me%hmaxp9 = me%hmax * cp9
            case default
                if (ia == 4) me%iopts(4) = 500000
                if (ia == 21) me%tolg = 0.0_wp
                me%iop(ia) = me%iopts(ia)
            end select
            k = k + incop(ia)
            cycle
        end if

        ! set the specified option
        j = iopt(k + 1)
        select case (incop(ia))
        case (1)
            ! option with no extra parameters
            me%iopts(ia) = 1
            if (ia > 2) me%iop(ia) = me%iopts(ia)
            k = k + incop(ia)
            cycle
        case (3)
            ! option with a second extra parameter
            select case (ia)
            case (10)
                me%noutko = iopt(k + 2)
                if (me%noutko < 0) then
                    call option_error(); return
                end if
            case (16)
                me%ntolf = iopt(k + 2)
                if (me%ntolf <= 0) then
                    call option_error(); return
                end if
            case default
                ! option 2: next output point is fopt(iopt(k+2)), of type j
                if (.not. (j == 3 .and. me%kmark /= 3 .and. &
                           me%xi(1)*(fopt(iopt(k+2)) - me%tmarka(1)) >= c0)) then
                    me%tmarka(1) = fopt(iopt(k+2))
                    me%kmark = j
                end if
                k = k + incop(ia)
                cycle
            end select
        case default
            ! option with one extra parameter
            if (ia == 12) then
                call stepsize_control()
                k = k + incop(ia)
                cycle
            end if
            if (ia == 4) me%ksout = j
            if (ia == 21) me%tolg = fopt(j)
        end select

        me%iopts(ia) = j * multj
        if (abs(ia - 7) <= 1) then
            ! special parameters for G-Stops
            me%igflg = 0
            me%ngtot = me%iopts(7) + max(me%iopts(6), 0)
            if (j > 500) then
                call option_error(); return
            end if
        end if
        ! test for errors
        if (j <= 0 .and. ia /= 5 .and. ia /= 17) then
            if ((j < -1) .or. (j == -1 .and. ia == 7) .or. &
                (ia == 4) .or. (ia == 11) .or. (ia >= 16)) then
                call option_error(); return
            end if
        end if
        me%iop(ia) = me%iopts(ia)
        k = k + incop(ia)
    end do

    ! usual return with no error
    me%liopt = k

    contains

        subroutine stepsize_nominal()
            !! nominal values for the stepsize control
            me%erep = cp3
            me%hinc = c2
            me%hdec = cp5
            me%hmin = erov10
            me%hmax = ovd10
        end subroutine stepsize_nominal

        subroutine stepsize_control()
            !! option 12: stepsize control
            if (me%iopts(12) == 0) call stepsize_nominal()
            me%iopts(12) = j * multj
            if (j == 0) then
                me%kqicon = -1
            else if (j > 0) then
                ! user values for stepsize control
                if (fopt(j) /= c0) me%hinc = max(c1p125, min(fopt(j), c4))
                if (fopt(j + 1) /= c0) me%hdec = min(cp875, max(fopt(j + 1), cp25))
                if (fopt(j + 2) /= c0) me%hmin = fopt(j + 2)
                if (fopt(j + 3) /= c0) me%hmax = fopt(j + 3)
                if ((me%hmin > me%hmax) .or. (me%hmax <= 0.0_wp)) then
                    call dmess([meemes, 28, 24, ltxtac, meret], mtxtaa, iopt, fopt(j+2:j+3))
                    me%kord2i = -4
                end if
                me%kqicon = -1
            else
                ! user has complete control of the stepsize
                me%erep = c1 / erov10
                me%hinc = -c2
                me%iop(8) = 1
                me%lincd = -2
                me%linc = -2
                me%robnd = c1
                me%tolg = 0.0_wp
            end if
            me%hmaxp9 = me%hmax * cp9
        end subroutine stepsize_control

        subroutine option_error()
            !! error in the iopt specifications
            call mess([meemes, 88, 24, 0, meivec, k + incop(ia) - 1, meret], mtxtaa, iopt)
            me%kord1i = 24
            me%kord2i = -4
            me%liopt = k
        end subroutine option_error

    end subroutine divaop
!*************************************************************************

!*************************************************************************
!>
! This subroutine:
!
!  1. Updates the difference table from the previous step (if not
!     done already).
!  2. Predicts what the values of the dependent variables, y, and
!     the difference table, dt, will be at the end of the current step.
!
!### History
!  * 1988-01-13 DIVAPR Krogh   Initial code.

    recursive subroutine divapr(me, y, yn, f, kord)

    class(diva_class), intent(inout) :: me
    real(wp), intent(inout) :: y(*)    !! Vector of predicted values computed by this subroutine.
    real(wp), intent(in) :: yn(*)      !! Vector of values of y computed on the last step.
    real(wp), intent(inout) :: f(*)    !! Vector of derivative values, and the difference tables.
    integer, intent(in) :: kord(*)     !! `kord(4:nte+3)` are the integration orders.

    integer :: i
    integer :: integ !! Number of integrations being done.
    integer :: j, k, kqq, l, n
    real(wp) :: temp(kdim)
    real(wp) :: tp1
    real(wp) :: xp

    real(wp), parameter :: c0 = 0.0_wp

    me%iy = 0
    l = me%ndtf - 1
    do i = 1, me%nte
        integ = me%kordi
        if (me%nkdko /= 0) integ = kord(me%nkdko + i - 1)
        kqq = kord(i + 3)
        if (kqq == 0) then
            ! equation is not being integrated
            me%iy = me%iy + abs(integ)
            l = l + me%numdt
            cycle
        end if
        n = kqq
        k = max(abs(kqq), 2)
        if (me%ldt /= 0) then
            ! get predicted differences from the updated difference table
            if (k > me%ksc) then
                ! modified divided differences
                f(l + k + 1) = f(l + k + 1) * me%beta(k + 1)
                temp(k) = f(l + k) * me%beta(k)
                f(l + k) = temp(k)
                do
                    k = k - 1
                    if (k <= me%ksc) exit
                    temp(k) = f(l + k) * me%beta(k)
                    f(l + k) = temp(k) + f(l + k + 1)
                end do
            else
                ! backward differences
                temp(k) = f(l + k)
                k = k - 1
            end if
            do
                temp(k) = f(l + k)
                f(l + k) = temp(k) + f(l + k + 1)
                k = k - 1
                if (k == 0) exit
            end do
        else
            ! update the difference table and get predicted differences
            tp1 = f(i) - f(l + 1)
            if (k > me%ksc) then
                ! modified divided differences
                f(l + k + 1) = (f(l + k + 1) + tp1) * me%beta(k + 1)
                temp(k) = (f(l + k) + tp1) * me%beta(k)
                f(l + k) = temp(k)
                do
                    k = k - 1
                    if (k <= me%ksc) exit
                    temp(k) = (f(l + k) + tp1) * me%beta(k)
                    f(l + k) = temp(k) + f(l + k + 1)
                end do
            else
                ! backward differences
                f(l + k + 1) = f(l + k + 1) + tp1
                temp(k) = f(l + k) + tp1
                f(l + k) = temp(k)
                k = k - 1
            end if
            do
                temp(k) = f(l + k) + tp1
                f(l + k) = temp(k) + f(l + k + 1)
                k = k - 1
                if (k == 0) exit
            end do
        end if
        ! compute the predicted y's using integration
        do
            me%iy = me%iy + 1
            xp = c0
            do j = n, 1, -1
                xp = xp + me%g(j, integ) * temp(j)
            end do
            k = integ - 1
            do j = k, 1, -1
                xp = xp + me%g(1, j) * yn(me%iy + j)
            end do
            y(me%iy) = yn(me%iy) + xp
            integ = integ - 1
            if (k <= 0) exit
        end do
        l = l + me%numdt
    end do
    me%ldt = -3

    end subroutine divapr
!*************************************************************************

!*************************************************************************
!>
! SUBROUTINE TO GIVE DEBUG PRINT FOR VARIABLE ORDER INTEGRATOR
!
!  LET ABS(LPRINT)=  10*N1 + N2     (N1,N2 DIGITS)
!    N1=1   DO NOT PRINT ANY VARIABLES EXTERNAL TO THE INTEGRATOR
!    N1=2   PRINT  TSPECS, CURRENT Y, PAST Y, CURRENT F,
!           ALL PERTINENT CONTENTS OF KORD, AND TOL.
!    N1=3   ABOVE + DIFFERENCE TABLES UP TO HIGHEST DIFFERENCE USED
!    N1=4   SAME AS N1=1 + ALL IN STORAGE ALLOCATED FOR DIFFERENCES
!
!    N2=1   DO NOT PRINT ANY VARIABLES INTERNAL TO THE INTEGRATOR
!    N2=2   PRINT ALL SCALAR VARIABLES IN INTERPOLATION COMMON BLOCK
!    N2=3   ABOVE + ALL SCALAR VARIABLES IN MAIN INTEG. COMMON BLOCK
!    N2=4   SAME AS N1=3 + ALL USED IN ARRAYS XI,BETA,ALPHA, FIRST
!           COLUMN OF G, GS,RBQ,SIGMA
!    N2=5   SAME AS N1=4 + ALL USED IN ARRAYS G,D,DS,V
!
!### History
!  * 2009-11-04 DIVADB Krogh Included TOLG, initilized the unitialized.
!  * 2000-12-01 DIVADB Krogh Removed unused parameter METXTF.
!  * 1996-07-02 DIVADB Krogh Transpose flag for matrix output in C.
!  * 1996-03-25 DIVADB Krogh Introduced TEXT1-TEXT4 to comply with F77.
!  * 1996-01-19 DIVADB Krogh Changed NTEXT to TEXT to agree with doc.
!  * 1995-04-26 DIVADB Krogh Fixed print of V & G's for high order eqs.
!  * 1994-11-11 DIVADB Krogh Declared all vars.
!  * 1994-10-20 DIVADB Krogh Changes to use M77CON
!  * 1994-09-12 DIVADB Krogh Added CHGTYP code.
!  * 1994-03-07 DIVADB Krogh Allow larger order in single precision.
!  * 1993-05-03 DIVADB Krogh Additions for Conversion to C.
!  * 1993-04-14 DIVADB Krogh Changes for new MESS usage.
!  * 1992-04-08 DIVADB Krogh Unused labels 10 and 60 removed.
!  * 1992-03-10 DIVADB Krogh Fixed value for KDIM in single p. version.
!  * 1992-02-17 DIVADB Krogh Made tabs depend on # digits output.
!  * 1991-11-04 DIVADB Krogh Switched to use MESS, DMESS
!  * 1990-03-08 DIVADB Krogh Unused stiff vars. set to 0.
!  * 1989-07-21 DIVADB Krogh Code for integrating discontinuities
!  * 1988-06-07 DIVADB Krogh Dim. of IVC2 and DVC2 upped by 1 (old bug)
!  * 1987-12-07 DIVADB Krogh Initial code.

    recursive subroutine DIVADB(me, LPRINT, TSPECS, Y, F, KORD, TEXT)

      class(diva_class), intent(inout) :: me

      integer LPRINT, KORD(*)
      character TEXT*(*)
      character TEXT1(1)*11, TEXT2(1)*4, TEXT3(1)*5, TEXT4(1)*4
      integer J, K, L, N1, N2
      integer ivc1(12), ivc2(65)
      real(wp) rvc2(8), dvc1(7), dvc2(7), evc(8)
      real(wp) TSPECS(*), Y(*)
      real(wp) F(*)

    ! Declarations for error message processing.
      integer, parameter :: MEDDIG = 12
      integer, parameter :: NEDDIG = -MEDDIG
      integer, parameter :: METDIG = 22
      integer, parameter :: METABS = 32
      integer, parameter :: MERET  = 51
      integer, parameter :: METEXT = 53
      integer, parameter :: METABL = 55
      integer, parameter :: MEIVEC = 57
      integer, parameter :: MEFVEC = 61
      integer, parameter :: MEFMAT = 62

      integer MACT0(3), MACT1(2), MACT2(7), MACT3(7), MACT4(8), &
     &   MACT5(11), MACT6(3), MACT7(14), MACTFV(4)

      integer, parameter :: KPI = 400301  !! wddtrr
      integer, parameter :: KPE = 1305501 !! wwddtrr
!
! ********* Error message text ***************
![Last 2 letters of Param. name]  [Text generating message.]
!AA $NKORD:    $B
!AB Int. Ord.: $B
!   $
!AC D.E. Ord.: $B
!   $
!AD Meth.Type: $B
!   $
!AE Tolerance Groups: $B
!AF Tolerances: $B
!   $
!AG $NDifferences$B
!AH Eq. $#
!AI Ord. $#
!   $
!AJ $NTN=$F$E
!   $
!AK $NIOPST=$I$TKORDI=$I$TKQMAXD=$I$TKQMAXI=$I$TLDT=$I$T$C
!   MAXDIF=$I$TMAXINT=$I$TNKDKO=$I$TNTE=$I$TNYNY=$I$TNDTF=$I$C
!   $TNUMDT=$I$E
!   $
!AL $NICF=$I$TICS=$I$TIGFLG=$I$TIGTYPE(1)=$I$TIGTYPE(2)=$I$T$C
!   IGSTOP(1)=$I$TIGSTOP(2)=$I$TILGREP=$I$TINGS=$I$TIOP3=$I$T$C
!   IOP4=$I$TIOP5=$I$TIOP6=$I$TIOP7=$I$TIOP8=$I$TIOP9=$I$T$C
!   IOP10=$I$TIOP11=$I$TIOP12=$I$TIOP13=$I$TIOP14=$I$TIOP15=$I$T$C
!   IOP16=$I$TIOP17=$I$TIOP18=$I$TIOP19=$I$TIOP20=$I$TIOP21=$I$T$C
!   IOP22=$I$TIOP21S=$I$TITOLEP=$I$TIY=$I$TKEMAX=$I$TKIS=$I$T$C
!   KMARK=$I$TKORD1I=$I$TKORD2I=$I$TKPRED=$I$TKQDCON=$I$T$C
!   KQICON=$I$TKQMAXS=$I$TKQMXDS=$I$TKQMXIL=$I$TKQMXIP=$I$T$C
!   KQMXIS=$I$TKSC=$I$TKSOUT=$I$TKSSTRT=$I$TKSTEP=$I$TLEX=$I$T$C
!   LINC=$I$TLINCD=$I$TLINCQ=$I$TLSC=$I$TMAXKQD=$I$TMAXKQI=$I$T$C
!   METHOD=$I$TNE=$I$TNEPTOL=$I$TNG=$I$TNGTOT=$I$TNOISEQ=$I$T$C
!   NOUTKO=$I$TNTOLF=$I$TNY=$I$E
!AM $NDNOISE=$F$TEAVE=$F$TEIMAX=$F$TEIMIN=$F$TEMAX=$F$T$C
!   EREP=$F$TROBND=$F$E
!   $
!AN $NTG(1)=$F$TTG(2)=$F$TTGSTOP(1)=$F$TTGSTOP(2)=$F$C
!   $TTMARK=$F$TTMARKX=$F$TTOUT=$F$E
!   $
!AO HC=$F$THDEC=$F$THINC=$F$THINCC=$F$THMAX=$F$T$C
!   HMAXP9=$F$THMIN=$F$T$N$E
!   $
!AP K$HXI(K)$HBETA(K)$HALPHA(K)$HG(K,1)$HRBQ(K)$HSIGMA(K)$H
!   GS(K)$HV(K)$HG(K,2..MAXINT)$E
!   $
!AQ $NEEPS2=$F$TEEPT75=$F$TEOVEP2=$F$TOVTM75=$F$TOVD10=$F$T$C
!   EEPS10=$F$TEEPS16=$F$TEROV10=$F$E

     integer, parameter :: LTXTAA =   1
     integer, parameter :: LTXTAB =  14
     integer, parameter :: LTXTAC =   1
     integer, parameter :: LTXTAD =   1
     integer, parameter :: LTXTAE =   1
     integer, parameter :: LTXTAF =  21
     integer, parameter :: LTXTAG =   1
     integer, parameter :: LTXTAH =  16
     integer, parameter :: LTXTAI =  22
     integer, parameter :: LTXTAJ =   1
     integer, parameter :: LTXTAK =   1
     integer, parameter :: LTXTAL =   1
     integer, parameter :: LTXTAM = 655
     integer, parameter :: LTXTAN =   1
     integer, parameter :: LTXTAO =   1
     integer, parameter :: LTXTAP =   1
     integer, parameter :: LTXTAQ =   1

      character MTXTAA(1) * (26)
      character MTXTAB(1) * (13)
      character MTXTAC(1) * (13)
      character MTXTAD(1) * (34)
      character MTXTAE(1) * (28)
      character MTXTAF(1) * (9)
      character MTXTAG(1) * (120)
      character MTXTAH(3) * (242)
      character MTXTAI(1) * (80)
      character MTXTAJ(1) * (68)
      character MTXTAK(1) * (84)
      character MTXTAL(1) * (88)
      data MTXTAA/'$NKORD:    $BInt. Ord.: $B'/
      data MTXTAB/'D.E. Ord.: $B'/
      data MTXTAC/'Meth.Type: $B'/
      data MTXTAD/'Tolerance Groups: $BTolerances: $B'/
      data MTXTAE/'$NDifferences$BEq. $#Ord. $#'/
      data MTXTAF/'$NTN=$F$E'/
      data MTXTAG/'$NIOPST=$I$TKORDI=$I$TKQMAXD=$I$TKQMAXI=$I$TLDT=$I$TM&
     &AXDIF=$I$TMAXINT=$I$TNKDKO=$I$TNTE=$I$TNYNY=$I$TNDTF=$I$TNUMDT=$I$&
     &E'/
      data MTXTAH/'$NICF=$I$TICS=$I$TIGFLG=$I$TIGTYPE(1)=$I$TIGTYPE(2)=$&
     &I$TIGSTOP(1)=$I$TIGSTOP(2)=$I$TILGREP=$I$TINGS=$I$TIOP3=$I$TIOP4=$&
     &I$TIOP5=$I$TIOP6=$I$TIOP7=$I$TIOP8=$I$TIOP9=$I$TIOP10=$I$TIOP11=$I&
     &$TIOP12=$I$TIOP13=$I$TIOP14=$I$TIOP15=$I$TIOP16=$I$TIOP17','=$I$TI&
     &OP18=$I$TIOP19=$I$TIOP20=$I$TIOP21=$I$TIOP22=$I$TIOP21S=$I$TITOLEP&
     &=$I$TIY=$I$TKEMAX=$I$TKIS=$I$TKMARK=$I$TKORD1I=$I$TKORD2I=$I$TKPRE&
     &D=$I$TKQDCON=$I$TKQICON=$I$TKQMAXS=$I$TKQMXDS=$I$TKQMXIL=$I$TKQMXI&
     &P=$I$TKQMXIS=$I$TKSC=$I$TKSOUT=$I$TKSS','TRT=$I$TKSTEP=$I$TLEX=$I$&
     &TLINC=$I$TLINCD=$I$TLINCQ=$I$TLSC=$I$TMAXKQD=$I$TMAXKQI=$I$TMETHOD&
     &=$I$TNE=$I$TNEPTOL=$I$TNG=$I$TNGTOT=$I$TNOISEQ=$I$TNOUTKO=$I$TNTOL&
     &F=$I$TNY=$I$E$NDNOISE=$F$TEAVE=$F$TEIMAX=$F$TEIMIN=$F$TEMAX=$F$TER&
     &EP=$F$TROBND=$F$E  '/
      data MTXTAI/'$NTG(1)=$F$TTG(2)=$F$TTGSTOP(1)=$F$TTGSTOP(2)=$F$TTMA&
     &RK=$F$TTMARKX=$F$TTOUT=$F$E'/
      data MTXTAJ/'HC=$F$THDEC=$F$THINC=$F$THINCC=$F$THMAX=$F$THMAXP9=$F&
     &$THMIN=$F$T$N$E'/
      data MTXTAK/'K$HXI(K)$HBETA(K)$HALPHA(K)$HG(K,1)$HRBQ(K)$HSIGMA(K)&
     &$HGS(K)$HV(K)$HG(K,2..MAXINT)$E'/
      data MTXTAL/'$NEEPS2=$F$TEEPT75=$F$TEOVEP2=$F$TOVTM75=$F$TOVD10=$F&
     &$TEEPS10=$F$TEEPS16=$F$TEROV10=$F$E'/
!
      data MACT0 / METABS, 10, MERET /
      data MACT1 / METEXT, MERET /
!                       1       2  3       4       5  6      7
      integer, parameter :: MACT2_0(*) = [METEXT, MEIVEC, 3, METEXT, MEIVEC, 0, MERET]
!                       1       2  3       4       5  6      7
      integer, parameter :: MACT3_0(*) = [METEXT, MEIVEC, 0, METEXT, MEFVEC, 0, MERET]
!                       1       2  3  4  5       6       7
      integer, parameter :: MACT4_0(*) = [METEXT, MEFMAT, 0, 0, 0, LTXTAI, LTXTAH, MERET]
!                       1   2       3       4   5       6  7       8
      integer, parameter :: MACT5_0(*) = [METABS, 12, METEXT, METABS, 18, METDIG, 5, METEXT, &
          METABS, 0, MERET]
!                       9 10     11
      data MACT6 / NEDDIG, 0, MERET /
!                         2 3 4   5 6 7 8 9  10  11  12 13 14
      integer, parameter :: MACT7_0(*) = [METABL, 0, 0, 0, KPI, 0, 0, 0, 0, KPE, KPE, KPE, 0, &
          0]
!                        1       2  3      4
      integer, parameter :: MACTFV_0(*) = [METEXT, MEFVEC, 3, MERET]
!
      data TEXT1 / '$NTSPECS:$B' /
      data TEXT2 / 'Y:$B' /
      data TEXT3 / 'YN:$B' /
      data TEXT4 / 'F:$B' /
!
! ********
! START OF CODE -- PRINT TEXT AND SET INDEX FOR F
! ********
!    Getting variables that are not yet assigned some values.
!++  Code for ~STIFF is active
      ! message action templates (set on each call: no saved state)
      MACT2 = MACT2_0
      MACT3 = MACT3_0
      MACT4 = MACT4_0
      MACT5 = MACT5_0
      MACT7 = MACT7_0
      MACTFV = MACTFV_0
      me%kqdcon = 0
      me%kqmxds = 0
      me%maxkqd = 0
!++  End
      me%gs(1) = 1.0_wp
      if (me%iop(6) == 0) then
        me%igtype(1) = 0
        me%igstop(1) = 0
        me%tg(1) = 0.0_wp
        me%tgstop(1) = 0.0_wp
      end if
      if (me%iop(7) == 0) then
        me%igtype(2) = 0
        me%igstop(2) = 0
        me%tg(2) = 0.0_wp
        me%tgstop(2) = 0.0_wp
      end if
      if (me%iop(6) + me%iop(7) == 0) then
        me%ings = 0
        me%ng = 0
      end if
      if (me%iop(10) == 0) me%noutko = 0
      J = 0
      call MESSFT(MACT0, TEXT)
!
      N1 = LPRINT / 10
      N2 = LPRINT - 10 * N1
      if (N1 <= 1) go to 80
! ********
! PRINT ALL EXTERNAL VARIABLES EXCEPT FOR THE DIFFERENCES
! ********
      MACTFV(3) = max(me%iop(5), 4)
      call DMESS(MACTFV, TEXT1, KORD, TSPECS)
      MACTFV(3) = me%ny
      call DMESS(MACTFV, TEXT2, KORD, Y)
      call DMESS(MACTFV, TEXT3, KORD, Y(me%nyny))
      MACTFV(3) = me%nte
      call DMESS(MACTFV, TEXT4, KORD, F)
      MACT2(6) = me%nte
      call MESS(MACT2, MTXTAA, KORD)
      if (me%nkdko > 0) call MESS(MACT2(4), MTXTAB, KORD(me%nkdko))
      if (me%iopst > 0) call MESS(MACT2(4), MTXTAC, KORD(me%iopst))
! WRITE TOL
      K = me%iop(16)
   70 if (KORD(K) < 0) K = K + 1
      K = K + 1
      if (KORD(K - 1) < me%nte) go to 70
      MACT3(3) = K - me%iop(16)
      MACT3(6) = MACT3(3)
      call DMESS(MACT3, MTXTAD, KORD(me%iop(16)), F(me%ntolf))
      if (N1 == 2) go to 80
! ********
! WRITE THE DIFFERENCE TABLES
! ********
      K = me%numdt
      if (N1 == 3) K = me%kqmaxs
      MACT4(3) = me%numdt
      MACT4(4) = -K
      MACT4(5) = me%nte
      call DMESS(MACT4, MTXTAE, KORD, F(me%ndtf))
!
   80 if (N2 <= 1) return
! ********
! WRITE SCALARS IN COMMON
! ********
      ! the variables printed, in the order of the original common blocks
      ivc1 = [me%iopst, me%kordi, me%kqmaxd, me%kqmaxi, me%ldt, me%maxdif, &
              me%maxint, me%nkdko, me%nte, me%nyny, me%ndtf, me%numdt]
      ivc2 = [me%icf, me%ics, me%igflg, me%igtype, me%igstop, me%ilgrep, &
              me%ings, me%iop(3:23), me%itolep, me%iy, me%kemax, me%kis, &
              me%kmark, me%kord1i, me%kord2i, me%kpred, me%kqdcon, me%kqicon, &
              me%kqmaxs, me%kqmxds, me%kqmxil, me%kqmxip, me%kqmxis, me%ksc, &
              me%ksout, me%ksstrt, me%kstep, me%lex, me%linc, me%lincd, &
              me%lincq, me%lsc, me%maxkqd, me%maxkqi, me%method, me%ne, &
              me%neptol, me%ng, me%ngtot, me%noiseq, me%noutko, me%ntolf, me%ny]
      rvc2 = [me%dnoise, me%eave, me%eimax, me%eimin, me%emax, me%erep, &
              me%robnd, me%snoise]
      dvc1 = [me%tg, me%tgstop, me%tmarka, me%tout]
      dvc2 = [me%hc, me%hdec, me%hinc, me%hincc, me%hmax, me%hmaxp9, me%hmin]
      evc = [eeps2, eept75, eovep2, ovtm75, ovd10, eeps10, eeps16, erov10]
      call DMESS(MACT1, MTXTAF, KORD, [me%tn])
!
! ===== COMMON 1  -- INTEGER
!
      call MESS(MACT1, MTXTAG, ivc1)
      if (N2 == 2) return
      call MESS(MACT6, MTXTAA, me%idat)
      MACT5(10) = MACT6(2) + 14
!
! ===== COMMON 2  -- INTEGER AND FLOATING POINT
!
      call DMESS(MACT5, MTXTAH, ivc2, rvc2)
      call DMESS(MACT1, MTXTAI, ivc2, dvc1)
      call DMESS(MACT1, MTXTAJ, ivc2, dvc2)
      if (N2 == 3) return
!         wddtrr              wddtrr
      J = 101000 * MACT6(2) + 800501
      MACT7(2) = 1
      MACT7(3) = me%kqmaxs
      MACT7(4) = 8
      do 90 K = 6, 9
         MACT7(K) = J
   90 continue
      if (N2 > 0) then
         MACT7(4) = 8 + me%maxint
         MACT7(13) = J
         L = min(me%maxint, 4)
         MACT7(14) = J + L - 2
      end if
      do 100 K = 1, MACT7(3)
         me%fdat(1) = me%xi(K)
         me%fdat(2) = me%beta(K)
         me%fdat(3) = me%alpha(K)
         me%fdat(4) = me%g(K, 1)
         me%fdat(5) = me%rbq(K)
         me%fdat(6) = me%sigma(K)
         me%fdat(7) = me%gs(K)
         if (N2 >= 4) then
            me%fdat(8) = me%v(K)
            do 95 J = 2, L
               me%fdat(7+J) = me%g(K, J)
   95       continue
         end if
         call DMESS(MACT7, MTXTAK, me%idat, me%fdat)
  100 continue
      call DMESS(MACT1, MTXTAL, me%idat, evc)
      return
    end subroutine divadb
!*************************************************************************

!*************************************************************************
!>
!  SUBROUTINE TO LOCATE OUTPUT POINTS AT ZEROS OF ARBITRARY
!  FUNCTIONS  **** GSTOPS **** FOR DIFFERENTIAL EQUATION
!  INTEGRATOR DODE (OR DIVA).
!
!### History
!  * 2001-09-07 DIVAG  Krogh  Changes to allow user tol on G-Stops.
!  * 1995-06-20 DIVAG  Krogh  Fixed problem introduced with last change.
!  * 1995-05-09 DIVAG  Krogh  Fixed G-Stop/discontinuity code interaction
!  * 1994-11-11 DIVAG  Krogh  Declared all vars.
!  * 1994-10-20 DIVAG  Krogh  Changes to use M77CON
!  * 1994-09-12 DIVAG  Krogh  Added CHGTYP code.
!  * 1994-08-17 DIVAG  Krogh  Modified internal comment.
!  * 1994-03-07 DIVAG  Krogh  Allow larger order in single precision.
!  * 1993-04-27 DIVAG  Krogh  Additions for Conversion to C.
!  * 1992-10-12 DIVAG  Krogh  Fixed G-Stop/discontinuity code interaction
!  * 1992-09-17 DIVAG  Krogh  Slight change in check for sign change.
!  * 1992-04-08 DIVAG  Krogh  Unused labels 140,150,230, and 250 removed.
!  * 1992-03-10 DIVAG  Krogh  Fixed value for KDIM in single p. version.
!  * 1990-01-29 DIVAG  Krogh  Added arg to call to DERMN.
!  * 1988-03-04 DIVAG  Krogh  Initial code.

    recursive subroutine divag(me, tspecs, y, f, kord, iflag, nstop, gnew, gt)

    class(diva_class), intent(inout) :: me
    real(wp), intent(inout) :: tspecs(*) !! the DIVA `tspecs` array
    real(wp), intent(inout) :: y(*)      !! the DIVA `y` array
    real(wp), intent(inout) :: f(*)      !! the DIVA `f` array
    integer, intent(inout) :: kord(*)    !! the DIVA `kord` array
    integer, intent(out) :: iflag  !! What to do next:
                                   !!
                                   !!  * 1 Normal return, no G-Stop: continue as usual.
                                   !!  * 2 Return from DIVAO only: an output point was passed
                                   !!    while looking for a G-Stop; give the usual output.
                                   !!  * 3 Return immediately (DIVAF / DIVAO), no G-Stop processing.
                                   !!  * 4 Compute `gnew` again with the new `tspecs(1)` and `y`,
                                   !!    and call DIVAG again.
                                   !!  * 5 A G-Stop was found (index `nstop`), with good convergence.
                                   !!  * 6 As 5, but the requested accuracy was not attained.
                                   !!  * 7 As 5, but convergence was in trouble.
                                   !!  * 8 Fatal error: DIVAG was called with bad values in `kord`.
    integer, intent(inout) :: nstop !! index of the G-Stop found (negative for an
                                    !! extrapolating G-Stop), or 0.
    real(wp), intent(inout) :: gnew(*) !! the current values of the G functions
    real(wp), intent(inout) :: gt(*)   !! values of the G functions saved by DIVAG

    integer :: i, ig

    ! for error messages
    integer, parameter :: memda1 = 27
    integer, parameter :: meret  = 51
    integer, parameter :: meemes = 52
    integer, parameter :: ltxtaa = 1
    integer, parameter :: ltxtab = 8
    character(len=95), parameter :: mtxtaa(1) = [ &
        'DIVAG$BCall with bad values of KORD.  KORD(1)=$I, KORD(2)=$I, when TSPECS(1)=$F and KSTEP=$M.$E']

    iflag = 1
    ig = kord(2)   ! 0 for an extrapolating G (called from DIVAF), 1 for interpolating (from DIVAO)
    if ((ig /= 0) .and. (ig /= 1)) then
        call dmess([memda1, me%kstep, meemes, 68, 24, 0, meret], mtxtaa, kord, tspecs)
        iflag = 8
        me%iop(17) = 6
        call kexit_return()
        return
    end if

    select case (me%igflg)
    case (3)
        ! continue checking the G's at a point where a G-Stop was located
        call scan()
    case (4:)
        call scan_all()
    case (2)
        ! user has been told that a G-Stop was found.  Test if called
        ! from output when the call should be from derivs
        if ((me%igtype(1) == 0) .and. (ig /= 0)) then
            call call_derivs()
        else
            ! protect against a noisy G near the zero
            if (gnew(me%ings) == 0.0_wp) gnew(me%ings) = gt(me%ings)
            call scan_all()
        end if
    case (1)
        ! iterating to find a G-Stop
        call continue_search()
    case default
        ! ********* initial point *********
        if (me%igflg == -3) then
            me%igflg = 5
            return
        end if
        me%igtype(ig + 1) = 0
        if ((me%iop(5 + ig + 1) <= 0) .or. (ig + me%igflg == -1)) then
            me%igflg = 5
        else
            me%igflg = ig - 2
        end if
        me%ng = me%iop(5 + 2 - ig)
        do i = 1, me%ng
            gt(i) = gnew(i)
        end do
        call store_last_g()
    end select

    contains

        subroutine scan_all()
            !! test all the G's for a change in sign
            me%ng = me%iop(5 + 2 - ig)
            me%ings = 0
            call scan()
        end subroutine scan_all

        subroutine scan()
            !! test for a change in the sign of a G, starting after `me%ings`
            do
                me%ings = me%ings + 1
                if (me%ings > me%ng) then
                    ! no (more) sign changes
                    if (me%igflg < 4) then
                        call after_search()
                    else if (me%igflg == 4) then
                        call no_change_at_output_point()
                    else
                        call store_last_g()
                    end if
                    return
                end if
                if (gnew(me%ings) == 0) then
                    if (gt(me%ings) == 0) cycle
                else if (gnew(me%ings) > 0) then
                    if (.not. (gt(me%ings) < 0)) then
                        gt(me%ings) = gnew(me%ings)
                        cycle
                    end if
                else
                    if (gt(me%ings) <= 0) then
                        gt(me%ings) = gnew(me%ings)
                        cycle
                    end if
                end if
                call sign_change()
                return
            end do
        end subroutine scan

        subroutine sign_change()
            !! a sign change has been found
            nstop = me%ings
            if (ig == 0) nstop = -me%ings
            if (me%igflg /= 5) then
                call start_zero_search()
            else if (ig /= 0) then
                ! an interpolated G changed sign
                call check_output_point()
            else
                ! back up differences and other stuff to the beginning of the step
                call divabu(me, f, kord)
                if (me%kord1i == 2) then
                    ! correcting
                    call retry_step()
                else if (me%lsc < 4) then
                    ! through the first step
                    call check_output_point()
                else if (me%lsc == 7) then
                    ! first derivative evaluation of the first step: find the
                    ! G-Stop, and use it to get a new initial stepsize
                    call start_zero_search()
                else
                    call new_stepsize()
                end if
            end if
        end subroutine sign_change

        subroutine new_stepsize()
            !! set a new stepsize after a sign change when starting
            me%g(1,1) = tspecs(1) - me%tn
            call retry_step()
        end subroutine new_stepsize

        subroutine retry_step()
            !! set kexit to try the new stepsize
            me%iop(17) = 1
            tspecs(1) = me%tn
            call to_kexit()
        end subroutine retry_step

        subroutine check_output_point()
            !! usual case: test if the sign change in G precedes the next output point
            me%iop(17) = ig + 2
            if (me%g(1,1) * (tspecs(1) - me%tmarka(1)) <= 0) then
                call start_zero_search()
            else
                ! set up to evaluate G at the output point
                me%igflg = 4
                tspecs(1) = me%tmarka(1)
                nstop = 0
                call interpolate()
            end if
        end subroutine check_output_point

        subroutine start_zero_search()
            !! initialize the zero finder
            me%told = me%tg(2 - ig)
            me%gold = gt(me%ings)
            me%tsave = tspecs(1)
            me%itolep = me%igflg
            me%igflg = 1
            me%iy = 0
            call zero_step()
        end subroutine start_zero_search

        subroutine continue_search()
            !! test if the zero has already been found
            if (me%iy < 1) then
                me%igflg = me%itolep
                ! set kord2i to initial value to avoid a loop
                me%kord2i = ig
                call scan()
            else if (me%iy > 1) then
                call zero_found()
            else
                call zero_step()
            end if
        end subroutine continue_search

        subroutine zero_step()
            !! one step of the zero finder
            call dzero(me%zs, tspecs(1), gnew(me%ings), me%told, me%gold, me%iy, me%tolg)
            if (me%iy /= 1) then
                ! convergence -- choose told to give a change in sign
                if (gnew(me%ings) == 0.0_wp) then
                    me%told = tspecs(1)
                else if (tspecs(1) == me%told) then
                else if (tspecs(1) > me%told) then
                    if (.not. (me%g(1,1) <= 0)) me%told = tspecs(1)
                else
                    if (me%g(1,1) < 0) me%told = tspecs(1)
                end if
                ! check if the sign change is due to noise
                tspecs(1) = me%told + me%xi(1)
            end if
            ! interpolate new y, and go compute G again
            call interpolate()
        end subroutine zero_step

        subroutine zero_found()
            !! the zero finder has converged
            logical :: noise
            tspecs(1) = me%told
            if (gnew(me%ings) == 0) then
                noise = .true.
            else if (gnew(me%ings) > 0) then
                noise = .not. (gt(me%ings) <= 0)
            else
                noise = gt(me%ings) < 0
            end if
            if (noise) then
                ! zero was evidently due to noise
                tspecs(1) = me%tsave
                me%iy = 0
            else
                ! save information about the stop
                me%igflg = 3
                me%tgstop(2 - ig) = tspecs(1)
                me%igtype(2 - ig) = me%iy + 3
                me%igstop(2 - ig) = nstop
            end if
            nstop = 0
            call interpolate()
        end subroutine zero_found

        subroutine no_change_at_output_point()
            !! no sign change at a T output point
            if (ig == 0) then
                ! set up for call to output
                me%kord1i = 7
                me%kord2i = -2
                iflag = 3
                call store_last_g()
            else
                ! adjust kexit and set up to give output
                me%iop(17) = me%iop(17) + 2
                me%kord1i = min(me%kmark, 5)
                kord(3) = me%kmark
                kord(1) = me%kord1i
                me%igflg = 5
                iflag = 2
                call kexit_return()
            end if
        end subroutine no_change_at_output_point

        subroutine after_search()
            !! after the search for a sign change: test if the user has been told of the G-Stop
            if (me%igflg == 2) then
                call check_extrapolated()
                return
            end if
            ! a G-Stop has been found
            if (me%lsc == 7) then
                ! starting
                call new_stepsize()
                return
            end if
            iflag = me%igtype(2 - ig)
            nstop = me%igstop(2 - ig)
            me%ings = abs(nstop)
            ! IGSTOP is not cleared when IGTYPE is reset, so it may still hold the
            ! index of an earlier G-stop.  Ignore it if no G-stop of this type is
            ! pending, else GT for that G is flipped and a spurious G-stop is
            ! reported later.  (Bug in original MATH77 code.)
            if (me%igtype(2 - ig) == 0) me%ings = 0
            if (me%ings == 0) then
                ! Only an extrapolating G-stop was found.  Set IGFLG as is done
                ! below, otherwise the next call (from DIVAF) re-reports the same
                ! G-stop forever.  (Bug in original MATH77 code.)
                if (ig /= 0) me%igflg = 2
                call tell_extrapolated()
                return
            end if
            gt(me%ings) = -gt(me%ings)
            if (ig == 0) then
                ! an extrapolated G-Stop was found, set up to check
                ! interpolated stops (if any)
                me%ng = me%iop(5 + 1)
                me%ings = 0
                iflag = 3
                nstop = me%igstop(2)
                call call_output()
            else
                me%igflg = 2
                if (me%igtype(1) /= 0) then
                    ! an interpolated G-Stop was found: check again in case of
                    ! multiple stops at exactly the same point
                    call call_output()
                else
                    call tell_extrapolated()
                end if
            end if
        end subroutine after_search

        subroutine tell_extrapolated()
            !! tell the user of an extrapolated G-Stop
            iflag = me%igtype(2)
            nstop = me%igstop(2)
            me%ings = abs(nstop)
            call call_derivs()
        end subroutine tell_extrapolated

        subroutine check_extrapolated()
            !! check that an extrapolated G-Stop is not missed
            if ((ig == 0) .or. (me%igtype(2) == 0)) then
                call to_kexit()
            else
                ! set to check for interpolated G's
                me%tg(1) = tspecs(1)
                me%igtype(1) = 0
                tspecs(1) = me%tgstop(2)
                me%ings = 0
                me%igflg = 3
                call interpolate()
            end if
        end subroutine check_extrapolated

        ! ********* the ways out *********

        subroutine interpolate()
            !! interpolate new y, and have the user compute G again
            call divain(me, tspecs(1:2), y, f, kord)
            iflag = 4
            me%kord2i = ig - 3
        end subroutine interpolate

        subroutine call_derivs()
            !! set so derivs is called with kord(1) = kpred
            me%kord1i = me%kpred
            me%kord2i = -3
        end subroutine call_derivs

        subroutine call_output()
            !! set so output is called with kord(1) = 7
            me%kord1i = 7
            me%kord2i = -2
            call store_tg()
        end subroutine call_output

        subroutine to_kexit()
            !! set so the integrator goes to the place directed by kexit
            nstop = 0
            me%igflg = 5
            iflag = 3
            call kexit_return()
        end subroutine to_kexit

        subroutine kexit_return()
            me%kord2i = -7
            call store_last_g()
        end subroutine kexit_return

        subroutine store_last_g()
            !! store info. on the last G computed
            me%igtype(2 - ig) = 0
            call store_tg()
        end subroutine store_last_g

        subroutine store_tg()
            me%tg(2 - ig) = tspecs(1)
        end subroutine store_tg

    end subroutine divag
!*************************************************************************

!*************************************************************************
!>
! Subroutine to find a bounded zero
!
!### Usage
!  Usage is as follows (of course, variations are possible.)
!  Somehow one has available X1, F1, X2, and F2 such
!  that F1 = F(X1), F2 = F(X2) and F1*F2 <= 0.
!  In addition, one should assign a value to TOL.
!
!```fortran
!     MODE = 0
! XXX call DZERO(X1,F1,X2,F2,MODE,TOL)
!     go to  (N1,N2,N3,N4,N5,N6), MODE
!  N1 COMPUTE  F1=F(X1)
!     go to XXX
!
!  N4 continue
!  N5 continue
!  N6 stop
!  N3 If you want to -- print results to note that error
!                       is too big.
!  N2 zero is found, do whatever you want to with it.
!```
!
!### History
!
!  * 2010-04-14 DZERO  Krogh  No discontinuity message if |F1-F2| small.
!  * 2010-04-12 DZERO  Krogh  Fixed KNKP to get discontinuity diagnostic.
!  * 2010-02-20 DZERO  Krogh  $G => $F for print out of iterations
!  * 2008-03-01 DZERO  Krogh  Minor change in diagnostic print.
!  * 2000-12-01 DZERO  Krogh  Removed unused variable C1P01.
!  * 1998-11-01 DZERO  Krogh  Set so errors stop less easily.
!  * 1998-11-01 DZERO  Krogh  For "mangle", INDIC replaced with MACT(3).
!  * 1996-03-30 DZERO  Krogh  Added external statement.
!  * 1995-11-09 DZERO  Krogh  Fixed so char. data at col. 72 is not ' '.
!  * 1994-11-11 DZERO  Krogh  Declared all vars.
!  * 1994-10-20 DZERO  Krogh  Changes to use M77CON
!  * 1994-09-08 DZERO  Krogh  Added CHGTYP code.
!  * 1993-04-27 DZERO  Krogh  Additions for Conversion to C.
!  * 1993-04-13 DZERO  Krogh  Minor change for new MESS.
!  * 1992-04-08 DZERO  Krogh  Unused label 400 removed.
!  * 1992-01-09 DZERO  Krogh  Moved calc. of XXMXO up (for error msg.)
!  * 1991-11-26 DZERO  Krogh  Converted to new error processor.
!  * 1988-08-14 DZERO  Krogh  Labels runumbered.
!  * 1988-03-07 DZERO  Krogh  Initial code.
!  * Algorithmic changes, vars. added to save stmt., Sept. 1987 by Krogh
!  * Modified for portability, April 1984 by Krogh.
!  * analysis and coding by Fred T.Krogh at the Jet Propulsion
!    Laboratory, Pasadena, Calif.  April 25, 1972.

    recursive subroutine DZERO(me, X1, F1, X2, F2, MODE, TOL)
      type(dzero_state), intent(inout) :: me

      integer :: MODE !! is a parameter used for communication between this
                      !! subroutine and the user. (The user should set MODE
                      !! only to initialize it to 0 before the first call)
                      !!
                      !! * `=1` compute F(X1) and call $ZERO
                      !! * `=2` F(X1) is approximately 0, the iteration is finished
                      !!   and the error criterion is satisfied.
                      !! * `=3` same as MODE=2, except the error criterion can
                      !!   not be satisfied.
                      !! * `=4` apparently the function has a discontinuity
                      !!   between X1 and X2 -- No zero can be found
                      !! * `=5` F1*F2 was greater than zero on the first call, and an attempt
                      !!   to bound the zero on both sides have failed.
                      !! * `=6` fatal error -- $ZERO was called after mode was set >=2.
                      !!   If $ZERO is called again, the program will be stopped.
                      !!   (Unless MODE is set to 0)
                      !! * `<0` If MODE is set <0 and $ZERO is called, no action is taken
                      !!   except that print is turned on for -MODE calls to $ZERO.
                      !!   This print gives all values of X and F used in the iteration.
      real(wp) :: X1 !! independent variable
      real(wp) :: X2 !! second value of independent variable
      real(wp) :: F1 !! dependent variable --  initially   F1=F(X1).
                             !! When MODE=1 (or 5) the user is to compute F(X1) given X1
      real(wp) :: F2 !! F(X2) on the initial entry.  When MODE = 2-4, F2=F(X2) and
                             !! F1*F2 <= 0.
      real(wp) :: TOL !! is the error tolerance:
                              !!
                              !! * `TOL>0` Iterate until values of X1 and X2 are known
                              !!   for which abs(X1-X2) <= tol and F1*F2 <= 0.
                              !! * `TOL<0` Iterate until a value of X1 is found for which
                              !!   abs(F1) <= abs(TOL).
                              !! * `TOL=0` Iterate until the zero is determined as
                              !!   precisely as possible.  MODE = 3 is impossible
                              !!   in this case.

    ! ************************* Usage of internal variables ****************
    !
    ! C0     Parameter = 0.
    ! C1     Parameter = 1.
    ! C1P25  Parameter = 1.25
    ! C2     Parameter = 2.
    ! C4     Parameter = 4.
    ! CP01   Parameter = 0.01
    ! CP125  Parameter = 1.25
    ! CP25   Parameter = 0.25
    ! CP5    Parameter = 0.5
    ! CP75   Parameter = 0.75
    ! CP99   Parameter = 0.99
    ! D1MACH Gets constants associated with floating point arithmetic.
    ! DFDXXX = (XXMXL/FFMFL) * (est. deriv. of f w.r.t. x at x = XX).  All
    !   derivatives are base on a second degree polynonial that interpolates
    !   the last three points generated.
    ! DFDXXX = (XXMXO/FFMFL) * (est. deriv. of f w.r.t. x at x = X0).
    ! DIV    If artificial subdivision of the interval is used, determines
    !   the amount of the sudivision.  (-XXMXOO * DIV / (1. + DIV))
    ! DMESS  Prints error messages.
    ! DXDFFF = (FFMFL/XXMXL) * (est. deriv. of x w.r.t. f at f = FF).
    ! DXDFFO = (FFMFO/XXMXL) * (est. deriv. of x w.r.t. f at f = FO).
    ! F1     (formal arg.) The last value of F computed, on return the value
    !   of F(X1).
    ! F2     (formal arg.) The other initial value provided for F.  Set to
    !   the value of F(X2) on returns.
    ! FDAT   Temporary storage for floating point values for messages.
    ! FF     Value of F1 after F is computed.
    ! FFDFO  FF / FO
    ! FFMFB  FFMFL + FLMFB = FF - value of FF 2 iterations back.
    ! FFMFL  FF - FL
    ! FL     Value of FF from the previous iteration.
    ! FLMFB  Value of FFMFL from the previous iteration
    ! FO     F(XO)
    ! I      Comments for LCHNG define how I is set.
    ! IDAT   Temporary storage for integer values for messages.
    ! J      This is 1 if FF <= 0., and is 2 if FF > 0.
    ! KNKP   KNKP(J) (see J above) is decreased by 3 when there are signs of
    !   decent convergence.  It is counted up when convergence is slow.
    ! KS     =-1  initially,
    !        = 0  whenever F changes sign, otherwise
    !        = number of times the sign of F has remained the same
    ! KTYP   = 1 if interpolation was used to get the last iterate, = 0 if
    !   an artificial subdivision was used.
    ! LCHG  the J-th continuation in the data statement for LCHG below gives
    ! new states for the case when the state number is J-1.  State 0 is the
    ! initial state.  The I-th entry on a row gives the state for case on I
    ! as follows:  (TP is the ratio (new f) / (last f of same sign)
    !    I = 1   TP < 0.01
    !    I = 2   .01 <= TP < 1
    !    I = 3   TP = 1
    !    I = 4   1 < TP <= 4
    !    I = 5   TP > 4.
    ! States are as follows:
    !    0   initial state, or big increase, or small increase in state 0
    !    1   after big decrease, perhaps followed by small decreases
    !    2   after one or more small decreases from state 0
    !    3   one or more small increases from state 2
    !    4   one or more small decreases from state 3
    !    5   decision made that noise is a problem on this side of zero.
    ! LINIT  - the maximum number of iterations that can be taken with out
    !   getting a sign change in F.
    ! LMODE  The value of MODE the last time in this routine.
    ! LNLP
    ! LTXTxx Names of this form are used in setting up data statements for
    !   error messages.  These names are generated automatically by PMESS,
    !   the program that makes up these messages.
    ! MACT   This array difines the actions to be taken by the error message
    !   program.  See comments in MESS for details.  MODE is set to MACT(3)
    !   on exit.
    ! MACT1  As for MACT except used for the diagnostic print.
    ! MExxxx Parameters defining constants used for interaction with the
    !   error message program MESS.  See comments there for definitions.
    ! MLOC   Contains locations in MTXTAA for error messages.
    ! MODE   (formal) See comments above.
    ! MTXTAA Text for error messages.
    ! MTXTAB Text for diagnostic message.
    ! MTXTAC Text for diagnostic message.
    ! NP     If > 0, gives number of iterations till diagnostic print stops.
    ! QFM
    ! QXM
    ! RND    Largest relative difference between succesive floating point
    !   numbers.
    ! SMALL  .5 / (RND * largest floating point number)
    ! TOL    (Formal) See description above.
    ! TOLX   Actually tolerance required for accuracy in X.  Usually =
    !   max(TOL, XRND).  It can be cut by a factor of 2 for use in setting
    !   bounds on an acceptable interval.
    ! TP     Ordinarily the ratio (FF / prev. FF of the same sign.
    ! TP1    Used for temporary storage.
    ! X1     (Formal) Value of x where F is to be computed, and value
    !   returned for the zero after convergence.
    ! X2     (Formal) Initially other value of x where F is given.  After
    !   convergence gives the other closest x which gives an F of opposite
    !   sign from that given by x1.
    ! XL     Value of XX from the previous iteration.
    ! XLMXB  Value of XXMXL from the previous iteration.
    ! XO     Value of x on opposite side of the zero from the current x.
    ! XRND   Best accuracy that one could hope for based on the finite
    !   precision of floating point numbers.
    ! XX     Current x, the last value of X1 where F was computed.
    ! XXMXL  XX - XL
    ! XXMXO  XX - XO = length of interval in which 0 lies.
    ! XXMXOL Value of XXMXO from a previous iteration.

      integer J, I

      integer, parameter :: LINIT = -40

      integer LCHG(30)
      real(wp) FF, FFDFO
      real(wp) QFM, QXM, TP, TP1, XXMXO
      real(wp) XRND, TOLX
      real(wp) XXMXL, FFMFL, FFMFB
      real(wp) DXDFFF, DXDFFO, DFDXXX, DFDXXO

      real(wp), parameter :: C0 = 0.0_wp
      real(wp), parameter :: C1 = 1.0_wp
      real(wp), parameter :: C2 = 2.0_wp
      real(wp), parameter :: C4 = 4.0_wp
      real(wp), parameter :: C8 = 8.0_wp
      real(wp), parameter :: CP125 = 0.125_wp
      real(wp), parameter :: CP25 = 0.25_wp
      real(wp), parameter :: CP75 = 0.75_wp
      real(wp), parameter :: CP5 = 0.5_wp
      real(wp), parameter :: C1P25 = 1.25_wp
      real(wp), parameter :: CP01 = 0.01_wp
      real(wp), parameter :: CP001 = 0.001_wp
      real(wp), parameter :: CP99 = 0.99_wp
      real(wp), parameter :: C1P031 = 1.03125_wp
!
!                      Declarations for error message processing.
!

      real(wp) FDAT(4)
      integer MACT1(2), MLOC(4), IDAT(2)

      integer, parameter :: MERET  = 51
      integer, parameter :: MEEMES = 52
      integer, parameter :: METEXT = 53

! ********* Error message text ***************
![Last 2 letters of Param. name]  [Text generating message.]
!AA DZERO$B
!AB Best bound for zero is [$F, $F], but tolerance is $F.$E
!AC Apparent discontinuity in function near X = $F.$E
!AD Can not find a sign change: X1=$F, X2=$F, F1=$F, F2=$F$E
!AE Called with MODE = $I.$E
!   $
!AF In DZERO -- X1=$F F1=$F KTYP=$I DIV=$G KS=$I$E
!   $
!AG             X2=$F F2=$F$E

      integer, parameter :: LTXTAA =   1
      integer, parameter :: LTXTAB =   8
      integer, parameter :: LTXTAC =  63
      integer, parameter :: LTXTAD = 112
      integer, parameter :: LTXTAE = 169
      integer, parameter :: LTXTAF =   1
      integer, parameter :: LTXTAG =   1

      character MTXTAA(1) * (193)
      character MTXTAB(1) * (46)
      character MTXTAC(1) * (25)
      data MTXTAA/'DZERO$BBest bound for zero is [$F, $F], but tolerance&
     & is $F.$EApparent discontinuity in function near X = $F.$ECan not$&
     & find a sign change: X1=$F, X2=$F, F1=$F, F2=$F$ECalled with MODE$&
     & = $I.$E'/
      data MTXTAB/'In DZERO -- X1=$F F1=$F KTYP=$I DIV=$F KS=$I$E'/
      data MTXTAC/'            X2=$F F2=$F$E'/
! **** End of automatically generated text
!                      1  2  3  4      5
      data MACT1 / METEXT, MERET /
      data MLOC / LTXTAB, LTXTAC, LTXTAD, LTXTAE /
!
      data LCHG /                                                       &
     &   1, 2, 0, 0, 0,                                                 &
     &   1, 1, 4, 5, 0,                                                 &
     &   1, 2, 3, 3, 0,                                                 &
     &   1, 4, 4, 3, 0,                                                 &
     &   1, 4, 5, 5, 0,                                                 &
     &   1, 5, 5, 5, 0 /

!
! INITIALIZE
!
      if (MODE < 0) then
         me%np = -1 - MODE
         return
      end if
      if (me%np > 0) then
         me%np = me%np - 1
         FDAT(1) = X1
         FDAT(2) = F1
         FDAT(3) = me%div
         IDAT(1) = me%ktyp
         IDAT(2) = me%ks
         call DMESS(MACT1, MTXTAB, IDAT, FDAT)
         if (MODE /= 0) then
            if (me%lmode < 1) go to 70
            if (me%lmode == 1) go to 80
            go to 450
         end if
         FDAT(1) = X2
         FDAT(2) = F2
         call DMESS(MACT1, MTXTAC, IDAT, FDAT)
      else if (MODE /= 0) then
         if (me%lmode < 1) go to 70
         if (me%lmode == 1) go to 80
         go to 450
      end if
!
      if (me%rnd == C0) then
         me%rnd = epsilon(1.0_wp)
         me%small = CP5 / (me%rnd * huge(1.0_wp))
      end if
      me%xl = X2
      me%fl = F2
   30 TP = C1
      MODE = 1
      me%mact(3) = 2
      me%xxmxol = C0
      me%knkp(1) = 0
      me%knkp(2) = 0
      me%lnlp(1) = 0
      me%lnlp(2) = 0
      me%ks = -1
      me%xx = X1
      FF = F1
      if (me%fl == 0) go to 75
      if (me%fl > 0) go to 50
   40 if (FF < 0) go to 60
      if (FF == 0) go to 230
      go to 100
   50 if (FF < 0) go to 100
      if (FF == 0) go to 230
   60 me%lmode = 0
!             Take care of points on same side of zero.
   70 FF = F1
      me%xx = X1
      TP = FF / me%fl
      if (TP < C0) go to 30
      me%lmode = me%lmode - 1
      if (me%lmode < LINIT) then
         me%mact(3) = 5
         FDAT(1) = me%xx
         FDAT(2) = me%xl
         FDAT(3) = FF
         FDAT(4) = me%fl
         go to 250
      end if
      if (TP > C1) then
         FF = me%fl
         me%xx = me%xl
         me%fl = F1
         me%xl = X1
      end if
      if (abs(FF) >= C8 * abs(me%fl-FF)) then
         TP = C8
      else
         TP = max(-CP25*dble(me%lmode), FF / (me%fl - FF))
      end if
      me%fl = FF
      me%xo = me%xl
      me%xl = me%xx
      if (me%xx == me%xo) me%xo = C1P031 * me%xx + sign(CP001, me%xx)
      me%xx = me%xx + TP * (me%xx - me%xo)
      X1 = me%xx
      MODE = 1
      return
!
   75 X1 = me%xl
      F1 = me%fl
      go to 250
! END OF INITIALIZATION
!
!
! ENTRY AFTER COMPUTING F FOR THE LAST ITERATE
   80 FF = F1
      TP = FF / me%fl
      if (TP == 0) go to 230
      if (TP > 0) go to 110
   90 TP = FF / me%fo
      me%ks = 0
  100 me%fo = me%fl
      me%xo = me%xl
      go to 120
  110 me%ks = me%ks + 1
  120 J = 1
      if (FF > C0) J = 2
      if (TP < C1) go to 150
      if (TP == C1) go to 140
  130 I = 4
      if (TP > C4) I = 5
      go to 160
  140 I = 3
      go to 160
  150 I = 2
      if (TP < CP01) I = 1
      if (TP < CP99) go to 170
  160 me%knkp(J) = me%knkp(J) + 1
      go to 180
  170 me%knkp(J) = 0
  180 XXMXO = me%xx - me%xo
      me%lnlp(J) = LCHG(5*me%lnlp(J) + I)
      if (me%lnlp(J) >= 4) then
         if (me%lnlp(3 - J) >= 4) go to 210
      end if
! XXMXO GIVES THE LENGTH OF THE INTERVAL INSIDE WHICH
! THE ZERO IS KNOWN TO LIE.
      if (C2 * abs(XXMXO) < abs(me%xxmxol)) then
         me%knkp(J) = max(0, me%knkp(1) - 3)
      end if
      me%xxmxol = XXMXO
      XRND = me%rnd * (abs(me%xx) + abs(me%xo) + me%small)
!
! TEST FOR CONVERGENCE
      if (TOL >= 0) go to 200
  190 continue
      if (abs(FF) <= abs(TOL)) go to 220
  200 continue
      TOLX = max(TOL, XRND)
      if (abs(XXMXO) > TOLX) go to 310
!
! CONVERGENCE -- PREPARE FOR FINAL EXIT
  210 if ((abs(XXMXO) > TOL) .and. (TOL /= C0)) then
         me%mact(3) = 3
         FDAT(3) = TOL
         if (XXMXO > 0) then
            FDAT(2) = me%xx
            FDAT(1) = me%xo
         else
            FDAT(1) = me%xx
            FDAT(2) = me%xo
         end if
      end if
! SET FINAL VALUES FOR X1,F1,X2,AND F2
  220 continue
      if (abs(FF) <= abs(me%fo)) go to 240
      F1 = me%fo
      X1 = me%xo
  230 me%fo = FF
      me%xo = me%xx
  240 X2 = me%xo
      F2 = me%fo
! TEST FOR DISCONTINUITY
      if ((me%knkp(1) > 5) .or. (me%knkp(2) > 5)) then
        if (abs(F1 - F2) > me%rnd * max(X1, 1.0_wp)) then
          me%mact(3) = 4
          FDAT(1) = me%xx
        end if
      end if
  250 MODE = me%mact(3)
      if (me%mact(3) <= 2) go to 420
      go to 430
! END OF CODE FOR FINAL EXIT
!
! F NOT DECREASING (OR THE FIRST ITERATE)
! PREPARE TO DIVIDE THE INTERVAL
  260 TP = C1
      if (me%ks < 0) go to 370
      if (me%ks == 0) go to 280
  270 if (me%ktyp == 0) go to 290
  280 me%div = C2
  290 continue
      me%div = max(me%div, FFDFO)
! KTYP=0 IF AND ONLY IF THE INTERVAL WAS DIVIDED (USING DIV)
! ON THE LAST ITERATION
      if (me%ktyp == 0) me%div = me%div * (C1P25 / (C1P25 - TP))
! DIVIDE THE INTERVAL AS SPECIFIED BY DIV
  300 TP1 = -XXMXO * (me%div/(me%div+C1))
      me%ktyp = 0
      go to 410
!
  310 continue
      XXMXL = me%xx - me%xl
      FFMFL = FF - me%fl
      FFDFO = abs(FF / me%fo)
      TOLX = CP5 * TOLX
      if (TP >= C1) go to 260
! DIVIDE THE INTERVAL IF F HAS HAD THE SAME SIGN FOR
! FOUR OR MORE TIMES IN SUCCESSION
      if (me%ks == 4) go to 340
      if (me%ks > 4) go to 290
  320 continue
      if (me%flmfb == C0) go to 340
! BEGINNING OF CODE TO DETERMINE IF INVERSE QUADRATIC
! INTERPOLATION IS TO BE USED.
      FFMFB = FFMFL + me%flmfb
      if (FFMFB == C0) go to 330
      QFM = C1 - (FFMFL / me%flmfb) * (me%xlmxb / XXMXL)
      QXM = C1 - (XXMXL / me%xlmxb) * (me%flmfb / FFMFL)
      DXDFFF = C1 + (FFMFL / FFMFB) * QFM
      DXDFFO = DXDFFF + C2 * ((me%fo - FF) / FFMFB) * QFM
      TP1 = XXMXL + me%xlmxb
      DFDXXX = C1 + (XXMXL / TP1) * QXM
      DFDXXO = DFDXXX + C2 * ((me%xo - me%xx) / TP1) * QXM
      TP1 = DXDFFF * DFDXXX
      if ((TP1 <= CP25) .or. (TP1 >= C4)) go to 330
      TP1 = DXDFFO * DFDXXO
      if ((TP1 > CP25) .and. (TP1 < C4)) go to 380
!
! DERIVATIVES DO NOT MATCH WELL ENOUGH
  330 continue
      if (me%ks == 0) then
         if (FFDFO < C1) go to 350
         if (FFDFO == C1) go to 370
         go to 360
      end if
  340 continue
      if ((me%ktyp == 0) .and. (TP >= CP75)) go to 290
      continue
      TP = C1 - TP
      if (TP <= FFDFO) go to 280
      FFDFO = FFDFO / TP
      me%div = CP125
      go to 290
  350 continue
      me%div = CP5 * max(max(CP25, FFDFO), TP / (C1P25 - min(TP, C1)))
      go to 300
  360 continue
      me%div = min(C4, CP5 * FFDFO)
      go to 300
! INTERPOLATE WITH SECANT METHOD
  370 TP1 = -XXMXL
      go to 390
!
! DERIVATIVES MATCH UP PRETTY WELL.
  380 continue
! INTERPOLATE USING THE INVERSE QUADRATIC
      TP1 = XXMXL * (QFM * (me%fl / FFMFB) - C1)
  390 TP1 = (FF/FFMFL) * TP1
      me%ktyp = 1
!
! EXIT TO GET F(X)
  410 continue
      me%fl = FF
      me%flmfb = FFMFL
      me%xlmxb = XXMXL
      me%xl = me%xx
! COMPUTE X1, INSURING THAT IT IS NOT TOO CLOSE TO THE
! ENDS OF THE INTERVAL
      me%xx = min(max(me%xl + TP1, min(me%xl, me%xo) + TOLX), max(me%xl, me%xo) - TOLX)
      X1 = me%xx
  420 me%lmode = MODE
      return
!
  430 me%mact(2) = 11*me%mact(3)  - 19
  440 me%mact(4) = MLOC(me%mact(3)-2)
      call DMESS(me%mact, MTXTAA, IDAT, FDAT)
      go to 420
!
! A CALL TO THE SUBROUTINE HAS BEEN MADE WITH MODE/=1
  450 IDAT(1) = MODE
      me%mact(3) = 6
      MODE = 6
      if (me%lmode /= 6) go to 430
      me%mact(2) = 99
      go to 440
    end subroutine dzero
!*************************************************************************

!*************************************************************************
!>
! This subroutine is intended for the use of other library routines.
! It is used to check the storage used by options for some array.
!
! INTCHK is an array that provides information on how storage has been
!   allocated.  Information is provided in groups of three words, after
!   an initial group of 4 that contain:
!    0. INTCHK(0) / 10 is the index to use for error messages, and
!       mod(INTCHK(0), 10) defines actions as follows:
!       Value  Action on Errors  Action if no errors
!         0    Prints & Stops               Returns
!         1    Prints & Returns             Returns
!         2    Prints & Stops      Prints & Returns
!         3    Prints & Returns    Prints & Returns
!        >3  Any error message will be continued, subtract 4 from the
!            value to get one of the actions above.
!    1. Contains LAST, 1 more than the index of the last location in
!       INTCHK used to store the information as described below.
!    2. The amount of storage available in the array being checked.  If
!       this is 0, it is assumed that the user would like to know what
!       size to declare for the array, and if it is -1, it is assumed
!       that a library routine is doing the check without knowing what
!       the declared size is.
!    3. The amount of storage required in this array if no options were
!       used.  (This + 1 is first loc. available for option storage.)
!   The rest should be set as follows, for k = 5, LAST, 3:
!    k-1 Option index, 0 indicates storage required by default.  (This
!        may depend on input parameters, but doesn't depend explicitly
!        on an option.)
!    k   If >0, gives the start of space used by the option.
!        If <0, gives -(amount of space required by an option), for
!               which a starting location is to be determined.
!    k+1 If preceding entry is >0, gives space required by the option.
!        Else it is assumed that the space requested is to be found,
!        and a diagnostic will be given if space can not be found.  Else
!        INTCHK(K+1) IOPT(INTCHK(k+1)) Diagnostic on successful alloc.?
!            0           ----          No
!            <0          ----          Yes
!            >0          /= -1       Yes
!            >0          == -1       No, and IOPT(INTCHK(k+1)) is set
!                                      to starting loc. of space found.
!        When this program finds the space for an option, values of
!        INTCHK(j) for j >= LAST will be used.  INTCHK(k+1) is set
!        temporarily to -(space required) and INTCHK(k-1) is reduced by
!        2000000 to flag the fact that the location index must be saved
!        after INTCHK(LAST).  INTCHK(LAST) is assumed to contain 1 if
!        the largest space requested is required, and to contain
!        -(minimal space needed) if the large amount requested is not
!        essential.
!   On exit, INTCHK(1) is set = -LAST if there was some kind of error.
!   (Unless the user has called MESS this return can't happen.)
!   INTCHK(2) is set to suggest a value for the storage to be declared.
!   The remaining locations are changed as follows:
!    k-1 Negated if there was a problem with this option, or if the
!        following location was initially <0.
!    k   Starting location used or suggested for the option.
!    k+1 Last location used or suggested for the option.
!
!        In addition if values of INTCHK(j) for j >= LAST are used,
!        INTCHK(j), for j = LAST+1, LAST+2, ..., will be set so that
!        INTCHK(j) is equal to (one of the k's above) - 1 for an option
!        that has had a starting location assigned, and INTCHK(LAST) is
!        set to the last index value for j in the above list.
!
! IOPT  This is stored to if INTCHK(k) is < 0, see above.
! ETEXT Input text of the form 'Package_name / Argument_name$E'.  Thus
!   for argument KORD of the package DIVA, this would = 'DIVA / KORD$E'.
!
! ************************** Variable definitions **********************
!
! ERRBAD Flag to use for error severity if get an error.  17 if errors
!        are to print but not stop, 57 otherwise.
! ETEXT  (Input) Used to construct error messages, see above.
! I      Induction variable for accessing INTCHK().
! INTCHK (InOut) See above.
! IOPT   (Out) If space information is being obtained results are saved
!        here.  See above.
! ISTRT  Starting index for placing options with unknown locations.
! KEX    Points to the last place in INTCHK where indices of entries
!        that have had locations determined here are stored.
! L      Temporary index.
! LAST   First free location in INTCHK.  (=INTCHK(1))
! LNEG   Index of the first INTCHK entry that is to be positioned.
! LOPT   Location in IOPT to get location of INTCHK entry that is
!        positioned.
! LTXTAx Variables setup by PMESS defining the locations in MTXTAA where
!        various error messages start.
! LTXTEE Location in MTXTAA where data in ETEXT is stored.
! LTXTZZ Number of characters available for saving ETEXT in MTXTAA.
! LWANT  -Number of locations wanted by INTCHK entry being positioned.
! MACT   Vector used to specify error printing actions, see MESS.
!        MACT(2) flags error/diagnostic level.  = 0 none; 07 is used to
!        get diagnostics only; and ERRBAD otherwise.
! MEEMES Parameter specifying that error message is to be printed.
! MEIDAT Parameter specifying location in INTCHK to start printing
!        integer in MESS.
! MEIMAT Parameter specifying an integer matrix is to be printed.
! MENTXT Parameter specifying location in INTCHK to start printing
!        text from MTXTAA in MESS.
! MERET  Parameter specifying the end of an error message.
! MESS   Routine to print error and diagnostc messages.
! METEXT Parameter specifying that text is to be printed.
! MI     Temporary index used to save in acceptable location.
! MTXTAA Used to contain error message text and instructions, see MESS.
! MTXTAx Character variables setup by PMESS and equivalenced into ETEXT
!        used to contain parts of the error messages.
! MTXTZZ As for MTXTAx, except not setup by PMESS.  Used to hold text
!        from ETEXT.
! MV     Temporary, which contains value associated with INTCHK(MI).
! N      Temporary value.
! NERBAD Array telling what to do concerning errrors.  ERRBAD is set
!        from NERBAD(mod(INTCHK(0), 10)), and the default value for
!        MACT(2) is set from NERBAD(INTCHK(0)+4).
!
!### History
!  * 1998-11-01 OPTCHK  Krogh  ERRSEV => MACT(2) for "mangle".
!  * 1996-05-13 OPTCHK  Krogh  Changes to use .C. and C%%.
!  * 1995-03-10 OPTCHK  Krogh  Added "abs(.) just below "do 140 ..."
!  * 1994-11-11 OPTCHK  Krogh  Declared all vars.
!  * 1993-05-17 OPTCHK  Krogh  Additions for Conversion to C.
!  * 1991-11-25 OPTCHK  Krogh  More comments, little clean up of code.
!  * 1991-10-09 OPTCHK  Krogh  More comments, little clean up of code.
!  * 1991-06-27 OPTCHK  Krogh  Initial Code.

    recursive subroutine OPTCHK(INTCHK, IOPT, ETEXT)

      integer INTCHK(0:*), IOPT(*)
      character ETEXT*(*)
      integer I, ISTRT, KEX, L, LAST, LNEG, LOPT, LWANT, MI, MV, N

      ! Declarations for error messages.
      integer, parameter :: MENTXT = 23
      integer, parameter :: MEIDAT = 24
      integer, parameter :: MECONT = 50
      integer, parameter :: MERET  = 51
      integer, parameter :: MEEMES = 52
      integer, parameter :: METEXT = 53
      integer, parameter :: MEIMAT = 58

      integer MACT(16), ERRBAD, NERBAD(0:7)
!
! ********* Error message text ***************
![Last 2 letters of Param. name]  [Text generating message.]
!AA OPTCHK$B
!AB "Option #" is negated if option needs attention.$N
!   "Option 0" is for space not associated with a specific option.$N
!   "First Loc." is negated if user did not set value.$N
!   Space avail. = $I; all options must have first loc. > $I$E
!AC Option #$HFirst Loc.$HLast Loc.$E
!AD From subprogram/argument: $B
!AE Space for ETEXT.$E

      integer, parameter :: LTXTAA =   1
      integer, parameter :: LTXTAB =   9
      integer, parameter :: LTXTAC = 233
      integer, parameter :: LTXTAD = 267
      integer, parameter :: LTXTAE = 295

      character MTXTAA(2) * (156)
      character MTXT(2) * (156)
!                          Next 4 lines not automatically generated
      integer, parameter :: LTXTEE = LTXTAE - 156 - 2
      integer, parameter :: LTXEND = 156
!
      data MTXTAA/'OPTCHK$B"Option #" is negated if option needs attenti&
     &on.$N"Option 0" is for space not associated with a specific option&
     &.$N"First Loc." is negated if user di','d not set value.$NSpace av&
     &ail. = $I; all options must have first loc. > $I$EOption #$HFirst$&
     & Loc.$HLast Loc.$EFrom subprogram/argument: $BSpace for ETEXT.$E'/
!
!                      1 2 3      4       5  6       7      8       9
      integer, parameter :: MACT_0(*) = [MEEMES, 0, 1, LTXTAD, MEIDAT, 2, MENTXT, LTXTAB, &
          METEXT, MEIMAT, 3, 3, 0, LTXTAC, -1, MERET]
!            10    13     14 15     16
      data NERBAD / 57, 17, 57, 17, 0, 0, 7, 7 /
!
! *************************** Start of Executable Code *****************
!
      ! message action templates (set on each call: no saved state)
      MACT = MACT_0
      MACT(3) = INTCHK(0) / 10
      MACT(16)=MERET
      I = INTCHK(0) - 10*MACT(3)
      if (I > 3) then
         I = I - 4
         MACT(16) = MECONT
      end if
      ERRBAD = NERBAD(I)
      MACT(2) = NERBAD(I+4)
      LAST = INTCHK(1)
      KEX = LAST
   20 LNEG = 0
      do 100 I = 5, LAST, 3
!       Loop to sort on the low indices -- Inefficient algorithm to keep
!       code short -- LAST should never be very big.
         MI = I
         MV = INTCHK(I)
         do 50 L = I+3, LAST, 3
!                                    Find mimimum from here down.
            if (INTCHK(L) < MV) then
               MI = L
               MV = INTCHK(L)
            end if
   50    continue
         if (MI /= I) then
!                                   Interchange to get low at top.
            do 70 L = -1, 1
               N = INTCHK(I+L)
               INTCHK(I+L) = INTCHK(MI+L)
               INTCHK(MI+L) = N
   70       continue
         end if
         if (MV < 0) then
!                Save loc. of last entry that needs space to be found.
            LNEG = I
         else if (LNEG == 0) then
!        Entry I and previous entries are in their correct sorted order.
            if (INTCHK(I+1) < 0) then
               if (INTCHK(I-1) < -1000000) then
                  INTCHK(I-1) = INTCHK(I-1) + 2000000
                  INTCHK(I+1) = -INTCHK(I+1)
!                            Save INTCHK index defining allocated space.
                  KEX = KEX + 1
                  INTCHK(KEX) = I - 1
               else
!                   Error -- Got request for a negative amount of space.
                  MACT(2) = ERRBAD
                  INTCHK(I-1) = -abs(INTCHK(I-1))
               end if
            end if
!                Save final location used by the option.
            INTCHK(I+1) = INTCHK(I) + INTCHK(I+1) - 1
            if (INTCHK(I) <= INTCHK(I-2)) then
!                                           Error -- options overlap.
               INTCHK(I-1) = -abs(INTCHK(I-1))
               MACT(2) = ERRBAD
            end if
         end if
  100 continue
      if (LNEG /= 0) then
!     Find spaces that need to be allocated, starting with the smallest.
         ISTRT = LNEG
         I = LNEG
  120    LWANT = INTCHK(LNEG)
         LOPT = INTCHK(LNEG+1)
         if (I == LNEG) then
!                         Make fake entry to get started.
            INTCHK(LNEG) = 1
            INTCHK(LNEG+1) = INTCHK(3)
         end if
         do 140 ISTRT = ISTRT, LAST-3, 3
            if(INTCHK(I)+abs(INTCHK(I+1))-LWANT < INTCHK(ISTRT+3))   &
     &         go to 150
            I = ISTRT + 3
  140    continue
  150    INTCHK(LNEG) = INTCHK(I) + abs(INTCHK(I+1))
         if (LOPT /= 0) then
            if (LOPT > 0) then
               if (IOPT(LOPT) == -1) then
                  IOPT(LOPT) = INTCHK(LNEG)
                  go to 160
               end if
            end if
!                     Error -- IOPT not expecting starting loc.
            INTCHK(LNEG-1) = -abs(INTCHK(LNEG-1))
            MACT(2) = ERRBAD
         end if
  160    INTCHK(LNEG+1) = LWANT
         INTCHK(LNEG-1) = INTCHK(LNEG-1) - 2000000
         if (LNEG < 8) go to 20
         I = LNEG
         LNEG = LNEG - 3
         go to 120
      end if
      if (INTCHK(LAST-1) > INTCHK(2)) then
         if (INTCHK(2) < 0) go to 180
         if (LAST /= KEX) then
            if (INTCHK(KEX) == LAST - 3) then
               if (INTCHK(LAST) <= 0) then
                  if (INTCHK(LAST-2)-INTCHK(LAST)-1 <= INTCHK(2)) then
                     INTCHK(LAST-1) = INTCHK(2)
                     go to 180
                  end if
               end if
            end if
         end if
         INTCHK(LAST-3) = -abs(INTCHK(LAST-3))
         MACT(2) = ERRBAD
      end if
  180 if (LAST /= KEX) INTCHK(LAST) = KEX
      if (MACT(2) > 0) then
  190    if (LAST /= KEX) then
            do 200 I = LAST+1, abs(KEX)
               INTCHK(INTCHK(I)+1) = -INTCHK(INTCHK(I)+1)
  200       continue
            if (KEX < 0) go to 210
            KEX = -KEX
         end if
         MACT(13) = (LAST - 4) / 3
         MTXT = MTXTAA   ! local copy, so the DATA text is never modified
         MTXT(2)(LTXTEE:LTXEND)=ETEXT(1:)
         call MESS(MACT, MTXT, INTCHK(1))
         if (MACT(2) > 10) INTCHK(1) = -LAST
         if (LAST /= KEX) go to 190
      end if
  210 INTCHK(2) = INTCHK(LAST-1)
      return
    end subroutine optchk
!*************************************************************************

!*************************************************************************
    end module diva_module
!*************************************************************************