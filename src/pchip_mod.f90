Module pchip_mod
  use kind_parameters_mod
  implicit none
  private
  public :: dpchez, dpchqa
contains

SUBROUTINE DPCHEZ ( N, X, F, D, SPLINE, WK, LWK, IERR )

!*****************************************************************************80
!
!! DPCHEZ sets up a spline or cubic Hermite interpolant.
!
!  Discussion:
!
!    Sets derivatives for spline (two continuous derivatives) or
!    Hermite cubic (one continuous derivative) interpolation.
!    Spline interpolation is smoother, but may not "look" right if the
!    data contains both "steep" and "flat" sections.  Hermite cubics
!    can produce a "visually pleasing" and monotone interpolant to
!    monotone data. This is an easy to use driver for the routines
!    by F. N. Fritsch. Various boundary
!    conditions are set to default values by DPCHEZ. Many other choices
!    are available in the subroutines PCHIC, DPCHIM and DPCHSP.
!
!    Use PCHEV to evaluate the resulting function and its derivative.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    David Kahaner
!
!  Reference:
!
!    Carl deBoor,
!    A Practical Guide to Splines,
!    Springer, 2001,
!    ISBN: 0387953663,
!    LC: QA1.A647.v27.
!
!    Fred Fritsch, Ralph Carlson,
!    Monotone Piecewise Cubic Interpolation,
!    SIAM Journal on Numerical Analysis,
!    Volume 17, Number 2, April 1980, pages 238-246.
!
!    Fred Fritsch,
!    Piecewise Cubic Hermite Interpolation Package, Final Specifications,
!    Lawrence Livermore National Laboratory,
!    Computer Documentation UCID-30194, August 1982.
!
!    Fred Fritsch, Judy Butland,
!    A Method for Constructing Local Monotone Piecewise
!    Cubic Interpolants,
!    SIAM Journal on Scientific and Statistical Computing,
!    Volume 5, Number 2, June 1984, pages 300-304.
!
!    David Kahaner, Cleve Moler, Steven Nash,
!    Numerical Methods and Software,
!    Prentice Hall, 1989,
!    ISBN: 0-13-627258-4,
!    LC: TA345.K34.
!
!  Calling sequence:   CALL  DPCHEZ (N, X, F, D, SPLINE, WK, LWK, IERR)
!
!     integer (KIND=ikind)  N, IERR,  LWK
!     real (KIND=rkind)  X(N), F(N), D(N), WK(*)
!     LOGICAL SPLINE
!
!  Parameters:
!
!     N -- (input) number of data points.  (Error return if N.LT.2 .)
!           If N=2, simply does linear interpolation.
!
!     X -- (input) real (KIND=rkind) array of independent variable values.  The
!           elements of X must be strictly increasing:
!                X(I-1) .LT. X(I),  I = 2(1)N.
!           (Error return if not.)
!
!     F -- (input) real (KIND=rkind) array of dependent variable values to be 
!    interpolated.  F(I) is value corresponding to X(I).
!
!     D -- (output) real (KIND=rkind) array of derivative values at 
!     the data points.
!
!     SPLINE -- (input) logical variable to specify if the interpolant
!           is to be a spline with two continuous derivaties
!           (set SPLINE=.TRUE.) or a Hermite cubic interpolant with one
!           continuous derivative (set SPLINE=.FALSE.).
!        Note: If SPLINE=.TRUE. the interpolating spline satisfies the
!           default "not-a-knot" boundary condition, with a continuous
!           third derivative at X(2) and X(N-1).
!              If SPLINE=.FALSE. the interpolating Hermite cubic will be
!           monotone if the input data is monotone. Boundary conditions
!           computed from the derivative of a local quadratic unless thi
!           alters monotonicity.
!
!     WK -- (scratch) real (KIND=rkind) work array, which must be declared by 
!     the calling program to be at least 2*N if SPLINE is .TRUE. and not used
!           otherwise.
!
!     LWK -- (input) length of work array WK. (Error return if
!           LWK.LT.2*N and SPLINE is .TRUE., not checked otherwise.)
!
!     IERR -- (output) error flag.
!           Normal return:
!              IERR = 0  (no errors).
!           Warning error:
!              IERR.GT.0  (can only occur when SPLINE=.FALSE.) means tha
!                 IERR switches in the direction of monotonicity were de
!                 When SPLINE=.FALSE.,  DPCHEZ guarantees that if the inp
!                 data is monotone, the interpolant will be too. This wa
!                 is to alert you to the fact that the input data was no
!                 monotone.
!           "Recoverable" errors:
!              IERR = -1  if N.LT.2 .
!              IERR = -3  if the X-array is not strictly increasing.
!              IERR = -7  if LWK is less than 2*N and SPLINE is .TRUE.
!             (The D-array has not been changed in any of these cases.)
!               NOTE:  The above errors are checked in the order listed,
!                   and following arguments have **NOT** been validated.
!
  implicit none

  integer (KIND=ikind) lwk
  integer (KIND=ikind) n

  integer (KIND=ikind) IERR
  real (KIND=rkind)  X(N), F(N), D(N), WK(LWK)
  LOGICAL SPLINE
  integer (KIND=ikind) IC(2), INCFD
  real (KIND=rkind)  VC(2)

  ic(1) = 0
  ic(2) = 0
  incfd = 1

  IF ( SPLINE ) THEN
    CALL  DPCHSP ( IC, VC, N, X, F, D, INCFD, WK, LWK, IERR )
  ELSE
    CALL  DPCHIM ( N, X, F, D, INCFD, IERR )
  end if

  RETURN
END SUBROUTINE DPCHEZ

FUNCTION DPCHQA ( N, X, F, D, A, B, IERR )

!*****************************************************************************80
!
!! DPCHQA: definite integral of spline or piecewise cubic Hermite interpolant.
!
!  Discussion:
!
!    Evaluates the definite integral of the cubic Hermite or spline
!    function defined by  N, X, F, D  over the interval [A, B].  This
!    is an easy to use driver for the routine DPCHIA by F.N. Fritsch.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    David Kahaner
!
!  Reference:
!
!    Fred Fritsch,
!    Piecewise Cubic Hermite Interpolation Package, Final Specifications,
!    Lawrence Livermore National Laboratory,
!    Computer Documentation UCID-30194, August 1982.
!
!    Fred Fritsch, Ralph Carlson,
!    Monotone Piecewise Cubic Interpolation,
!    SIAM Journal on Numerical Analysis,
!    Volume 17, Number 2, April 1980, pages 238-246.
!
!    David Kahaner, Cleve Moler, Steven Nash,
!    Numerical Methods and Software,
!    Prentice Hall, 1989,
!    ISBN: 0-13-627258-4,
!    LC: TA345.K34.
!
!  Calling sequence:
!
!           VALUE = DPCHQA (N, X, F, D, A, B, IERR)
!
!     integer (KIND=ikind)  N, IERR
!     real (KIND=rkind)  X(N), F(N), D(N), A, B
!
!  Parameters:
!
!     VALUE -- (output) VALUE of the requested integral.
!
!     N -- (input) number of data points.  (Error return if N.LT.2 .)
!
!     X -- (input) real (KIND=rkind) array of independent variable
!           values.  The elements of X must be strictly increasing:
!                X(I-1) .LT. X(I),  I = 2(1)N.
!           (Error return if not.)
!
!     F -- (input) real (KIND=rkind) array of function values.
!           F(I) is the value corresponding to X(I).
!
!     D -- (input) real (KIND=rkind) array of derivative values.  D(I) is
!           the value corresponding to X(I).
!
!     A,B -- (input) the limits of integration.
!           NOTE:  There is no requirement that [A,B] be contained in
!                  [X(1),X(N)].  However, the resulting integral value
!                  will be highly suspect, if not.
!
!     IERR -- (output) error flag.
!           Normal return:
!              IERR = 0  (no errors).
!           Warning errors:
!              IERR = 1  if  A  is outside the interval [X(1),X(N)].
!              IERR = 2  if  B  is outside the interval [X(1),X(N)].
!              IERR = 3  if both of the above are true.  (Note that this
!                        means that either [A,B] contains data interval
!                        or the intervals do not intersect at all.)
!           "Recoverable" errors:
!              IERR = -1  if N.LT.2 .
!              IERR = -3  if the X-array is not strictly increasing.
!                (Value has not been computed in any of these cases.)
!               NOTE:  The above errors are checked in the order listed,
!                   and following arguments have **NOT** been validated.
!
  implicit none

  real (KIND=rkind) dpchqa
  integer (KIND=ikind)  N, IERR
  real (KIND=rkind)  X(N), F(N), D(N), A, B
  integer (KIND=ikind)  INCFD
!  real (KIND=rkind)  DPCHIA
  LOGICAL SKIP

  incfd = 1
  skip = .true.

  DPCHQA  =  DPCHIA ( N, X, F, D, INCFD, SKIP, A, B, IERR )

  RETURN
END FUNCTION DPCHQA







!************************************** PRIVATE Level 1








SUBROUTINE DPCHSP ( IC, VC, N, X, F, D, INCFD, WK, NWK, IERR )

!*****************************************************************************80
!
!! DPCHSP: derivatives for Hermite representation of cubic spline interpolant.
!
!  Discussion:
!
!    Set derivatives needed to determine the Hermite represen-
!    tation of the cubic spline interpolant to given data, with
!    specified boundary conditions.
!
!    Computes the Hermite representation of the cubic spline inter-
!    polant to the data given in X and F satisfying the boundary
!    conditions specified by IC and VC.
!
!    To facilitate two-dimensional applications, includes an increment
!    between successive values of the F- and D-arrays.
!
!    The resulting piecewise cubic Hermite function may be evaluated
!    by DPCHFE or DPCHFD.
!
!    This is a modified version of C. de Boor's cubic spline
!    routine CUBSPL.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Fred Fritsch
!
!  Reference:
!
!    Carl deBoor,
!    A Practical Guide to Splines,
!    Springer, 2001,
!    ISBN: 0387953663,
!    LC: QA1.A647.v27.
!
!  Calling sequence:
!
!        PARAMETER  (INCFD = ...)
!        integer (KIND=ikind)  IC(2), N, NWK, IERR
!        real (KIND=rkind)  VC(2), X(N), F(INCFD,N), D(INCFD,N), WK(NWK)
!
!        CALL  DPCHSP (IC, VC, N, X, F, D, INCFD, WK, NWK, IERR)
!
!  Parameters:
!
!     IC -- (input) integer (KIND=ikind) array of length 2 specifying desired
!           boundary conditions:
!           IC(1) = IBEG, desired condition at beginning of data.
!           IC(2) = IEND, desired condition at end of data.
!
!           IBEG = 0  to set D(1) so that the third derivative is con-
!              tinuous at X(2).  This is the "not a knot" condition
!              provided by de Boor's cubic spline routine CUBSPL.
!              < This is the default boundary condition. >
!           IBEG = 1  if first derivative at X(1) is given in VC(1).
!           IBEG = 2  if second derivative at X(1) is given in VC(1).
!           IBEG = 3  to use the 3-point difference formula for D(1).
!                     (Reverts to the default b.c. if N.LT.3 .)
!           IBEG = 4  to use the 4-point difference formula for D(1).
!                     (Reverts to the default b.c. if N.LT.4 .)
!          NOTES:
!           1. An error return is taken if IBEG is out of range.
!           2. For the "natural" boundary condition, use IBEG=2 and
!              VC(1)=0.
!
!           IEND may take on the same values as IBEG, but applied to
!           derivative at X(N).  In case IEND = 1 or 2, the value is
!           given in VC(2).
!
!          NOTES:
!           1. An error return is taken if IEND is out of range.
!           2. For the "natural" boundary condition, use IEND=2 and
!              VC(2)=0.
!
!     VC -- (input) real*8 array of length 2 specifying desired boundary
!           values, as indicated above.
!           VC(1) need be set only if IC(1) = 1 or 2 .
!           VC(2) need be set only if IC(2) = 1 or 2 .
!
!     N -- (input) number of data points.  (Error return if N.LT.2 .)
!
!     X -- (input) real*8 array of independent variable values.  The
!           elements of X must be strictly increasing:
!                X(I-1) .LT. X(I),  I = 2(1)N.
!           (Error return if not.)
!
!     F -- (input) real*8 array of dependent variable values to be
!           interpolated.  F(1+(I-1)*INCFD) is value corresponding to
!           X(I).
!
!     D -- (output) real*8 array of derivative values at the data
!           points.  These values will determine the cubic spline
!           interpolant with the requested boundary conditions.
!           The value corresponding to X(I) is stored in
!                D(1+(I-1)*INCFD),  I=1(1)N.
!           No other entries in D are changed.
!
!     INCFD -- (input) increment between successive values in F and D.
!           This argument is provided primarily for 2-D applications.
!           (Error return if  INCFD.LT.1 .)
!
!     WK -- (scratch) real*8 array of working storage.
!
!     NWK -- (input) length of work array.
!           (Error return if NWK.LT.2*N .)
!
!     IERR -- (output) error flag.
!           Normal return:
!              IERR = 0  (no errors).
!           "Recoverable" errors:
!              IERR = -1  if N.LT.2 .
!              IERR = -2  if INCFD.LT.1 .
!              IERR = -3  if the X-array is not strictly increasing.
!              IERR = -4  if IBEG.LT.0 or IBEG.GT.4 .
!              IERR = -5  if IEND.LT.0 of IEND.GT.4 .
!              IERR = -6  if both of the above are true.
!              IERR = -7  if NWK is too small.
!               NOTE:  The above errors are checked in the order listed,
!                   and following arguments have **NOT** been validated.
!             (The D-array has not been changed in any of these cases.)
!              IERR = -8  in case of trouble solving the linear system
!                         for the interior derivative values.
!             (The D-array may have been changed in this case.)
!             (             Do **NOT** use it!                )
!
  implicit none

  integer (KIND=ikind)  IC(2), N, INCFD, NWK, IERR
  real (KIND=rkind)  VC(2), X(*), F(INCFD,*), D(INCFD,*), WK(2,*)
  integer (KIND=ikind)  IBEG, IEND, INDEX, J, NM1
  real (KIND=rkind)  G, HALF, ONE, STEMP(3), XTEMP(4)

  SAVE HALF, ONE
!  real (KIND=rkind)  DPCHDF

  DATA  HALF/.5D0/, ONE/1.D0/
!
!  CHECK ARGUMENTS.
!
  IF ( N.LT.2 )  GO TO 5001
  IF ( INCFD.LT.1 )  GO TO 5002
  DO J = 2, N
     IF ( X(J).LE.X(J-1) )  GO TO 5003
  end do

  IBEG = IC(1)
  IEND = IC(2)
  IERR = 0
  IF ( (IBEG.LT.0).OR.(IBEG.GT.4) )  IERR = IERR - 1
  IF ( (IEND.LT.0).OR.(IEND.GT.4) )  IERR = IERR - 2
  IF ( IERR.LT.0 )  GO TO 5004
!
!  FUNCTION DEFINITION IS OK.  GO ON.
!
  IF ( NWK .LT. 2*N )  GO TO 5007
!
!  COMPUTE FIRST DIFFERENCES OF X SEQUENCE AND STORE IN WK(1,.). ALSO,
!  COMPUTE FIRST DIVIDED DIFFERENCE OF DATA AND STORE IN WK(2,.).
!
  DO J=2,N
     WK(1,J) = X(J) - X(J-1)
     WK(2,J) = (F(1,J) - F(1,J-1))/WK(1,J)
  end do
!
!  SET TO DEFAULT BOUNDARY CONDITIONS IF N IS TOO SMALL.
!
  IF ( IBEG.GT.N )  IBEG = 0
  IF ( IEND.GT.N )  IEND = 0
!
!  SET UP FOR BOUNDARY CONDITIONS.
!
  IF ( (IBEG == 1).OR.(IBEG == 2) )  THEN
     D(1,1) = VC(1)
  ELSE IF (IBEG .GT. 2)  THEN
!
!  PICK UP FIRST IBEG POINTS, IN REVERSE ORDER.
!
     DO  J = 1, IBEG
        INDEX = IBEG-J+1
!
!  INDEX RUNS FROM IBEG DOWN TO 1.
!
        XTEMP(J) = X(INDEX)
        IF (J .LT. IBEG)  STEMP(J) = WK(2,INDEX)
     end do

     D(1,1) = DPCHDF (IBEG, XTEMP, STEMP, IERR)

     IF (IERR .NE. 0)  GO TO 5009
     IBEG = 1
  end if

  IF ( (IEND == 1).OR.(IEND == 2) )  THEN
     D(1,N) = VC(2)
  ELSE IF (IEND .GT. 2)  THEN
!
!  PICK UP LAST IEND POINTS.
!
     DO J = 1, IEND
        INDEX = N-IEND+J
!
!  INDEX RUNS FROM N+1-IEND UP TO N.
!
        XTEMP(J) = X(INDEX)
        IF (J .LT. IEND)  STEMP(J) = WK(2,INDEX+1)
     end do

     D(1,N) = DPCHDF (IEND, XTEMP, STEMP, IERR)

     IF (IERR .NE. 0)  GO TO 5009
     IEND = 1
  end if
!
!  BEGIN CODING FROM CUBSPL
!
!  A TRIDIAGONAL LINEAR SYSTEM FOR THE UNKNOWN SLOPES S(J) OF
!  F  AT X(J), J=1,...,N, IS GENERATED AND THEN SOLVED BY GAUSS ELIM-
!  INATION, WITH S(J) ENDING UP IN D(1,J), ALL J.
!  WK(1,.) AND WK(2,.) ARE USED FOR TEMPORARY STORAGE.
!
!  CONSTRUCT FIRST EQUATION FROM FIRST BOUNDARY CONDITION, OF THE FORM
!  WK(2,1)*S(1) + WK(1,1)*S(2) = D(1,1)
!
  IF (IBEG == 0)  THEN
     IF (N == 2)  THEN
!
!  NO CONDITION AT LEFT END AND N = 2.
!
        WK(2,1) = ONE
        WK(1,1) = ONE
        D(1,1) = 2.0_rkind * WK(2,2)
     ELSE
!
!  NOT-A-KNOT CONDITION AT LEFT END AND N .GT. 2.
!
        WK(2,1) = WK(1,3)
        WK(1,1) = WK(1,2) + WK(1,3)
        D(1,1) =((WK(1,2) + 2.0_rkind * WK(1,1))*WK(2,2)*WK(1,3) &
                          + WK(1,2)**2*WK(2,3)) / WK(1,1)
     end if
  ELSE IF (IBEG == 1)  THEN
!
!  SLOPE PRESCRIBED AT LEFT END.
!
     WK(2,1) = ONE
     WK(1,1) = 0.0_rkind
  ELSE
!
!  SECOND DERIVATIVE PRESCRIBED AT LEFT END.
!
     WK(2,1) = 2.0_rkind
     WK(1,1) = ONE
     D(1,1) = 3.0_rkind *WK(2,2) - HALF*WK(1,2)*D(1,1)
  end if
!
!  IF THERE ARE INTERIOR KNOTS, GENERATE THE CORRESPONDING EQUATIONS AND
!  CARRY OUT THE FORWARD PASS OF GAUSS ELIMINATION, AFTER WHICH THE J-TH
!  EQUATION READS    WK(2,J)*S(J) + WK(1,J)*S(J+1) = D(1,J).
!
  NM1 = N-1
  IF (NM1 .GT. 1)  THEN
     DO J=2,NM1
        IF (WK(2,J-1) == 0.0_rkind )  GO TO 5008
        G = -WK(1,J+1)/WK(2,J-1)
        D(1,J) = G*D(1,J-1) &
                    + 3.0_rkind *(WK(1,J)*WK(2,J+1) + WK(1,J+1)*WK(2,J))
        WK(2,J) = G*WK(1,J-1) + 2.0_rkind * (WK(1,J) + WK(1,J+1))
     end do
  end if
!
!  CONSTRUCT LAST EQUATION FROM SECOND BOUNDARY CONDITION, OF THE FORM
!  (-G*WK(2,N-1))*S(N-1) + WK(2,N)*S(N) = D(1,N)
!
!  IF SLOPE IS PRESCRIBED AT RIGHT END, ONE CAN GO DIRECTLY TO BACK-
!  SUBSTITUTION, SINCE ARRAYS HAPPEN TO BE SET UP JUST RIGHT FOR IT
!  AT THIS POINT.
!
  IF (IEND == 1)  GO TO 30

  IF (IEND == 0)  THEN
     IF (N == 2 .AND. IBEG == 0)  THEN
!
!  NOT-A-KNOT AT RIGHT ENDPOINT AND AT LEFT ENDPOINT AND N = 2.
!
        D(1,2) = WK(2,2)
        GO TO 30
     ELSE IF ((N == 2) .OR. (N == 3 .AND. IBEG == 0))  THEN
!
!  EITHER (N=3 AND NOT-A-KNOT ALSO AT LEFT) OR (N=2 AND *NOT*
!  NOT-A-KNOT AT LEFT END POINT).
!
        D(1,N) = 2.0_rkind * WK(2,N)
        WK(2,N) = ONE
        IF (WK(2,N-1) == 0.0_rkind )  GO TO 5008
        G = -ONE/WK(2,N-1)
     ELSE
!
!  NOT-A-KNOT AND N .GE. 3, AND EITHER N.GT.3 OR  ALSO NOT-A-
!  KNOT AT LEFT END POINT.
!
        G = WK(1,N-1) + WK(1,N)
!
!  DO NOT NEED TO CHECK FOLLOWING DENOMINATORS (X-DIFFERENCES).
!
        D(1,N) = ((WK(1,N)+2.0_rkind * G)*WK(2,N)*WK(1,N-1) &
                    + WK(1,N)**2*(F(1,N-1)-F(1,N-2))/WK(1,N-1))/G
        IF (WK(2,N-1) == 0.0_rkind )  GO TO 5008
        G = -G/WK(2,N-1)
        WK(2,N) = WK(1,N-1)
     end if
  ELSE
!
!  SECOND DERIVATIVE PRESCRIBED AT RIGHT ENDPOINT.
!
     D(1,N) = 3.0_rkind *WK(2,N) + HALF*WK(1,N)*D(1,N)
     WK(2,N) = 2.0_rkind
     IF (WK(2,N-1) == 0.0_rkind )  GO TO 5008
     G = -ONE/WK(2,N-1)
  end if
!
!  COMPLETE FORWARD PASS OF GAUSS ELIMINATION.
!
  WK(2,N) = G*WK(1,N-1) + WK(2,N)
  IF (WK(2,N) == 0.0_rkind )   GO TO 5008
  D(1,N) = (G*D(1,N-1) + D(1,N))/WK(2,N)
!
!  CARRY OUT BACK SUBSTITUTION
!
   30 CONTINUE
  DO J=NM1,1,-1
     IF (WK(2,J) == 0.0_rkind )  GO TO 5008
     D(1,J) = (D(1,J) - WK(1,J)*D(1,J+1))/WK(2,J)
  end do
!
!  END  CODING FROM CUBSPL.
!
  RETURN
!
!  ERROR RETURNS.
!
 5001 CONTINUE
!     N.LT.2 RETURN.
  IERR = -1
  CALL XERMSG ('SLATEC', 'DPCHSP', &
     'NUMBER OF DATA POINTS LESS THAN TWO', IERR, 1)
  RETURN
!
 5002 CONTINUE
!     INCFD.LT.1 RETURN.
  IERR = -2
  CALL XERMSG ('SLATEC', 'DPCHSP', 'INCREMENT LESS THAN ONE', IERR, 1)
  RETURN
!
 5003 CONTINUE
!     X-ARRAY NOT STRICTLY INCREASING.
  IERR = -3
  CALL XERMSG ('SLATEC', 'DPCHSP', &
     'X-ARRAY NOT STRICTLY INCREASING', IERR, 1)
  RETURN
!
 5004 CONTINUE
!     IC OUT OF RANGE RETURN.
  IERR = IERR - 3
  CALL XERMSG ('SLATEC', 'DPCHSP', 'IC OUT OF RANGE', IERR, 1)
  RETURN
!
 5007 CONTINUE
!     NWK TOO SMALL RETURN.
  IERR = -7
  CALL XERMSG ('SLATEC', 'DPCHSP', 'WORK ARRAY TOO SMALL', IERR, 1)
  RETURN
!
 5008 CONTINUE
!     SINGULAR SYSTEM.
!   THEORETICALLY, THIS CAN ONLY OCCUR IF SUCCESSIVE X-VALUES
!   ARE EQUAL, WHICH SHOULD ALREADY HAVE BEEN CAUGHT (IERR=-3).
  IERR = -8
  CALL XERMSG ('SLATEC', 'DPCHSP', 'SINGULAR LINEAR SYSTEM', IERR, 1)
  RETURN
!
 5009 CONTINUE
!     ERROR RETURN FROM DPCHDF.  THIS CASE SHOULD NEVER OCCUR.
  IERR = -9
  CALL XERMSG ('SLATEC', 'DPCHSP', 'ERROR RETURN FROM DPCHDF', &
   IERR, 1)

  RETURN
END SUBROUTINE DPCHSP

SUBROUTINE DPCHIM ( N, X, F, D, INCFD, IERR )

!*****************************************************************************80
!
!! DPCHIM sets derivatives for a monotone piecewise cubic Hermite interpolant.
!
!  Discussion:
!
!    Set derivatives needed to determine a monotone piecewise
!    cubic Hermite interpolant to given data.  Boundary values
!    are provided which are compatible with monotonicity.  The
!    interpolant will have an extremum at each point where 
!    monotonicity switches direction.  See DPCHIC if user control
!    is desired over boundary or switch conditions.
!
!    Sets derivatives needed to determine a monotone piecewise cubic
!    Hermite interpolant to the data given in X and F.
!
!    Default boundary conditions are provided which are compatible
!    with monotonicity.  (See DPCHIC if user control of boundary con-
!    ditions is desired.)
!
!    If the data are only piecewise monotonic, the interpolant will
!    have an extremum at each point where monotonicity switches direc-
!    tion.  (See DPCHIC if user control is desired in such cases.)
!
!    To facilitate two-dimensional applications, includes an increment
!    between successive values of the F- and D-arrays.
!
!    The resulting piecewise cubic Hermite function may be evaluated
!    by DPCHFE or DPCHFD.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Fred Fritsch
!
!  Reference:
!
!    Fred Fritsch, Ralph Carlson,
!    Monotone Piecewise Cubic Interpolation,
!    SIAM Journal on Numerical Analysis,
!    Volume 17, Number 2, April 1980, pages 238-246.
!
!    Fred Fritsch, Judy Butland,
!    A Method for Constructing Local Monotone Piecewise
!    Cubic Interpolants,
!    SIAM Journal on Scientific and Statistical Computing,
!    Volume 5, Number 2, June 1984, pages 300-304.
!
!  Calling sequence:
!
!        PARAMETER  (INCFD = ...)
!        integer (KIND=ikind)  N, IERR
!        real (KIND=rkind)  X(N), F(INCFD,N), D(INCFD,N)
!
!        CALL  DPCHIM (N, X, F, D, INCFD, IERR)
!
!  Parameters:
!
!     N -- (input) number of data points.  (Error return if N.LT.2 .)
!           If N=2, simply does linear interpolation.
!
!     X -- (input) real*8 array of independent variable values.  The
!           elements of X must be strictly increasing:
!                X(I-1) .LT. X(I),  I = 2(1)N.
!           (Error return if not.)
!
!     F -- (input) real*8 array of dependent variable values to be
!           interpolated.  F(1+(I-1)*INCFD) is value corresponding to
!           X(I).  DPCHIM is designed for monotonic data, but it will
!           work for any F-array.  It will force extrema at points where
!           monotonicity switches direction.  If some other treatment of
!           switch points is desired, DPCHIC should be used instead.
! 
!     D -- (output) real*8 array of derivative values at the data
!           points.  If the data are monotonic, these values will
!           determine a monotone cubic Hermite function.
!           The value corresponding to X(I) is stored in
!                D(1+(I-1)*INCFD),  I=1(1)N.
!           No other entries in D are changed.
!
!     INCFD -- (input) increment between successive values in F and D.
!           This argument is provided primarily for 2-D applications.
!           (Error return if  INCFD.LT.1 .)
!
!     IERR -- (output) error flag.
!           Normal return:
!              IERR = 0  (no errors).
!           Warning error:
!              IERR.GT.0  means that IERR switches in the direction
!                 of monotonicity were detected.
!           "Recoverable" errors:
!              IERR = -1  if N.LT.2 .
!              IERR = -2  if INCFD.LT.1 .
!              IERR = -3  if the X-array is not strictly increasing.
!             (The D-array has not been changed in any of these cases.)
!               NOTE:  The above errors are checked in the order listed,
!                   and following arguments have **NOT** been validated.
!
  implicit none

  integer (KIND=ikind)  N, INCFD, IERR
  real (KIND=rkind)  X(*), F(INCFD,*), D(INCFD,*)
  integer (KIND=ikind)  I, NLESS1
  real (KIND=rkind)  DEL1, DEL2, DMAX, DMIN, DRAT1, DRAT2, DSAVE
  real (KIND=rkind) H1, H2, HSUM, HSUMT3, W1, W2
!  real (KIND=rkind)  DPCHST
!
!  CHECK ARGUMENTS.
!
  IF ( N.LT.2 )  GO TO 5001
  IF ( INCFD.LT.1 )  GO TO 5002
  DO I = 2, N
     IF ( X(I).LE.X(I-1) )  GO TO 5003
  end do
!
!  FUNCTION DEFINITION IS OK, GO ON.
!
  IERR = 0
  NLESS1 = N - 1
  H1 = X(2) - X(1)
  DEL1 = (F(1,2) - F(1,1))/H1
  DSAVE = DEL1
!
!  SPECIAL CASE N=2.  USE LINEAR INTERPOLATION.
!
  IF ( NLESS1 .le. 1) then
    D(1,1) = DEL1
    D(1,N) = DEL1
    return
  end if
!
!  NORMAL CASE  (N .GE. 3).
!
  H2 = X(3) - X(2)
  DEL2 = (F(1,3) - F(1,2))/H2
!
!  SET D(1) VIA NON-CENTERED THREE-POINT FORMULA, ADJUSTED TO BE
!  SHAPE-PRESERVING.
!
  HSUM = H1 + H2
  W1 = (H1 + HSUM)/HSUM
  W2 = -H1/HSUM
  D(1,1) = W1*DEL1 + W2*DEL2
  IF ( DPCHST(D(1,1),DEL1) .LE. 0.0_rkind )  THEN
     D(1,1) = 0.0_rkind
  ELSE IF ( DPCHST(DEL1,DEL2) .LT. 0.0_rkind )  THEN
!
!  NEED DO THIS CHECK ONLY IF MONOTONICITY SWITCHES.
!
     DMAX = 3.0_rkind *DEL1
     IF (ABS(D(1,1)) .GT. ABS(DMAX))  D(1,1) = DMAX
  end if
!
!  LOOP THROUGH INTERIOR POINTS.
!
  DO I = 2, NLESS1

     IF ( 2 < I ) then
       H1 = H2
       H2 = X(I+1) - X(I)
       HSUM = H1 + H2
       DEL1 = DEL2
       DEL2 = (F(1,I+1) - F(1,I))/H2
     end if
!
!  SET D(I)=0 UNLESS DATA ARE STRICTLY MONOTONIC.
!
     D(1,I) = 0.0_rkind
!     IF ( DPCHST(DEL1,DEL2) )  42, 41, 45
!
!  COUNT NUMBER OF CHANGES IN DIRECTION OF MONOTONICITY.
!
!   41    CONTINUE
!     IF (DEL2 == 0.0_rkind )  GO TO 50
!     IF ( DPCHST(DSAVE,DEL2) .LT. 0.0_rkind )  IERR = IERR + 1
!     DSAVE = DEL2
!     GO TO 50
!
!   42    CONTINUE
!     IERR = IERR + 1
!     DSAVE = DEL2
!     GO TO 50
!
!  USE BRODLIE MODIFICATION OF BUTLAND FORMULA.
!
!   45    CONTINUE
!     HSUMT3 = HSUM+HSUM+HSUM
!     W1 = (HSUM + H1)/HSUMT3
!     W2 = (HSUM + H2)/HSUMT3
!     DMAX = MAX( ABS(DEL1), ABS(DEL2) )
!     DMIN = MIN( ABS(DEL1), ABS(DEL2) )
!     DRAT1 = DEL1/DMAX
!     DRAT2 = DEL2/DMAX
!     D(1,I) = DMIN/(W1*DRAT1 + W2*DRAT2)
!
!   50    CONTINUE
     If ( DPCHST(DEL1,DEL2) .lt. 0 ) Then
        IERR = IERR + 1
        DSAVE = DEL2
     Else If ( DPCHST(DEL1,DEL2) .eq. 0 ) Then
        IF (DEL2 == 0.0_rkind ) Then
           Continue
        Else
           IF ( DPCHST(DSAVE,DEL2) .LT. 0.0_rkind )  IERR = IERR + 1
           DSAVE = DEL2
        End IF
     Else
        HSUMT3 = HSUM+HSUM+HSUM
        W1 = (HSUM + H1)/HSUMT3
        W2 = (HSUM + H2)/HSUMT3
        DMAX = MAX( ABS(DEL1), ABS(DEL2) )
        DMIN = MIN( ABS(DEL1), ABS(DEL2) )
        DRAT1 = DEL1/DMAX
        DRAT2 = DEL2/DMAX
        D(1,I) = DMIN/(W1*DRAT1 + W2*DRAT2)
     End If

  end do
!
!  SET D(N) VIA NON-CENTERED THREE-POINT FORMULA, ADJUSTED TO BE
!  SHAPE-PRESERVING.
!
  W1 = -H2/HSUM
  W2 = (H2 + HSUM)/HSUM
  D(1,N) = W1*DEL1 + W2*DEL2
  IF ( DPCHST(D(1,N),DEL2) .LE. 0.0_rkind )  THEN
     D(1,N) = 0.0_rkind
  ELSE IF ( DPCHST(DEL1,DEL2) .LT. 0.0_rkind )  THEN
!
!  NEED DO THIS CHECK ONLY IF MONOTONICITY SWITCHES.
!
     DMAX = 3.0_rkind *DEL2
     IF (ABS(D(1,N)) .GT. ABS(DMAX))  D(1,N) = DMAX
  end if

  RETURN
!
!  ERROR RETURNS.
!
 5001 CONTINUE
!     N.LT.2 RETURN.
  IERR = -1
  CALL XERMSG ('SLATEC', 'DPCHIM', &
    'NUMBER OF DATA POINTS LESS THAN TWO', IERR, 1)
  RETURN

 5002 CONTINUE
!     INCFD.LT.1 RETURN.
  IERR = -2
  CALL XERMSG ('SLATEC', 'DPCHIM', 'INCREMENT LESS THAN ONE', IERR, 1)
  RETURN

 5003 CONTINUE
!     X-ARRAY NOT STRICTLY INCREASING.
  IERR = -3
  CALL XERMSG ('SLATEC', 'DPCHIM', &
    'X-ARRAY NOT STRICTLY INCREASING', IERR, 1)
  RETURN
END SUBROUTINE DPCHIM

FUNCTION DPCHIA ( N, X, F, D, INCFD, SKIP, A, B, IERR )

!*****************************************************************************80
!
!! DPCHIA evaluates the definite integral of a piecewise cubic Hermite function.
!
!  Discussion:
!
!    Evaluate the definite integral of a piecewise cubic
!    Hermite function over an arbitrary interval.
!
!    Evaluates the definite integral of the cubic Hermite function
!    defined by  N, X, F, D  over the interval [A, B].
!
!    To provide compatibility with DPCHIM and DPCHIC, includes an
!    increment between successive values of the F- and D-arrays.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Fred Fritsch
!
!  Calling sequence:
!
!        PARAMETER  (INCFD = ...)
!        integer (KIND=ikind)  N, IERR
!        real (KIND=rkind)  X(N), F(INCFD,N), D(INCFD,N), A, B
!        real (KIND=rkind)  VALUE, DPCHIA
!        LOGICAL  SKIP
!
!        VALUE = DPCHIA (N, X, F, D, INCFD, SKIP, A, B, IERR)
!
!  Parameters:
!
!     VALUE -- (output) value of the requested integral.
!
!     N -- (input) number of data points.  (Error return if N.LT.2 .)
!
!     X -- (input) real*8 array of independent variable values.  The
!           elements of X must be strictly increasing:
!                X(I-1) .LT. X(I),  I = 2(1)N.
!           (Error return if not.)
!
!     F -- (input) real*8 array of function values.  F(1+(I-1)*INCFD) is
!           the value corresponding to X(I).
!
!     D -- (input) real*8 array of derivative values.  D(1+(I-1)*INCFD)
!           is the value corresponding to X(I).
!
!     INCFD -- (input) increment between successive values in F and D.
!           (Error return if  INCFD.LT.1 .)
!
!     SKIP -- (input/output) logical variable which should be set to
!           .TRUE. if the user wishes to skip checks for validity of
!           preceding parameters, or to .FALSE. otherwise.
!           This will save time in case these checks have already
!           been performed (say, in DPCHIM or DPCHIC).
!           SKIP will be set to .TRUE. on return with IERR.GE.0 .
!
!     A,B -- (input) the limits of integration.
!           NOTE:  There is no requirement that [A,B] be contained in
!                  [X(1),X(N)].  However, the resulting integral value
!                  will be highly suspect, if not.
!
!     IERR -- (output) error flag.
!           Normal return:
!              IERR = 0  (no errors).
!           Warning errors:
!              IERR = 1  if  A  is outside the interval [X(1),X(N)].
!              IERR = 2  if  B  is outside the interval [X(1),X(N)].
!              IERR = 3  if both of the above are true.  (Note that this
!                        means that either [A,B] contains data interval
!                        or the intervals do not intersect at all.)
!           "Recoverable" errors:
!              IERR = -1  if N.LT.2 .
!              IERR = -2  if INCFD.LT.1 .
!              IERR = -3  if the X-array is not strictly increasing.
!                (VALUE will be zero in any of these cases.)
!               NOTE:  The above errors are checked in the order listed,
!                   and following arguments have **NOT** been validated.
!              IERR = -4  in case of an error return from DPCHID (which
!                         should never occur).
!
  implicit none

  real (KIND=rkind) dpchia
  integer (KIND=ikind)  N, INCFD, IERR
  real (KIND=rkind)  X(*), F(INCFD,*), D(INCFD,*), A, B
  LOGICAL  SKIP

  integer (KIND=ikind)  I, IA, IB, IERD, IL, IR
  real (KIND=rkind)  VALUE, XA, XB
!  real (KIND=rkind)  DCHFIE, DPCHID

  VALUE = 0.0_rkind
!
!  CHECK ARGUMENTS.
!
  IF ( .not. SKIP ) then
    IF ( N.LT.2 )  GO TO 5001
    IF ( INCFD.LT.1 )  GO TO 5002
    DO I = 2, N
      IF ( X(I).LE.X(I-1) )  GO TO 5003
    end do
  end if

  skip = .true.
!
!  FUNCTION DEFINITION IS OK, GO ON.
!
  IERR = 0

  IF ( (A.LT.X(1)) .OR. (A.GT.X(N)) ) then
    IERR = IERR + 1
  end if

  IF ( (B.LT.X(1)) .OR. (B.GT.X(N)) ) then
    IERR = IERR + 2
  end if
!
!  COMPUTE INTEGRAL VALUE.
!
  IF (A .NE. B)  THEN
     XA = MIN (A, B)
     XB = MAX (A, B)
     IF (XB .LE. X(2))  THEN
!
!  INTERVAL IS TO LEFT OF X(2), SO USE FIRST CUBIC.
!
        VALUE = DCHFIE (X(1),X(2), F(1,1),F(1,2), &
                                   D(1,1),D(1,2), A, B)

     ELSE IF (XA .GE. X(N-1))  THEN
!
!  INTERVAL IS TO RIGHT OF X(N-1), SO USE LAST CUBIC.
!
        VALUE = DCHFIE(X(N-1),X(N), F(1,N-1),F(1,N), &
                                  D(1,N-1),D(1,N), A, B)
     ELSE
!
!  NORMAL CASE: XA.LT.XB, XA.LT.X(N-1), XB.GT.X(2).
!  LOCATE IA AND IB SUCH THAT
!  X(IA-1).LT.XA.LE.X(IA).LE.X(IB).LE.XB.LE.X(IB+1)
!
        IA = 1
        DO I = 1, N-1
           IF (XA .GT. X(I))  IA = I + 1
        end do
!
!  IA = 1 IMPLIES XA.LT.X(1) .  OTHERWISE,
!  IA IS LARGEST INDEX SUCH THAT X(IA-1).LT.XA,.
!
        IB = N
        DO I = N, IA, -1
           IF (XB .LT. X(I))  IB = I - 1
        end do
!
!  IB = N IMPLIES XB.GT.X(N) .  OTHERWISE,
!  IB IS SMALLEST INDEX SUCH THAT XB.LT.X(IB+1) .
!
!  COMPUTE THE INTEGRAL.
!
        IF (IB .LT. IA)  THEN
!
!  THIS MEANS IB = IA-1 AND (A,B) IS A SUBSET OF (X(IB),X(IA)).
!
           VALUE = DCHFIE (X(IB),X(IA), F(1,IB),F(1,IA), &
                                      D(1,IB),D(1,IA), A, B)

        ELSE
!
!  FIRST COMPUTE INTEGRAL OVER (X(IA),X(IB)).
!  (Case (IB == IA) is taken care of by initialization
!  of VALUE to ZERO.)
!
           IF (IB .GT. IA)  THEN
              VALUE = DPCHID (N, X, F, D, INCFD, SKIP, IA, IB, IERD)

              IF (IERD .LT. 0)  GO TO 5004
           end if
!
!  THEN ADD ON INTEGRAL OVER (XA,X(IA)).
!
           IF (XA .LT. X(IA))  THEN
              IL = MAX(1, IA-1)
              IR = IL + 1
              VALUE = VALUE + DCHFIE (X(IL),X(IR), F(1,IL),F(1,IR), &
                                       D(1,IL),D(1,IR), XA, X(IA))
           end if
!
!  THEN ADD ON INTEGRAL OVER (X(IB),XB).
!
           IF (XB .GT. X(IB))  THEN
              IR = MIN (IB+1, N)
              IL = IR - 1
              VALUE = VALUE + DCHFIE (X(IL),X(IR), F(1,IL),F(1,IR), &
                                        D(1,IL),D(1,IR), X(IB), XB)
           end if
!
!  FINALLY, ADJUST SIGN IF NECESSARY.
!
           IF (A .GT. B)  VALUE = -VALUE
        end if
     end if
  end if

  DPCHIA = VALUE

  RETURN
!
!  ERROR RETURNS.
!
 5001 CONTINUE
!     N.LT.2 RETURN.
  IERR = -1
  CALL XERMSG ('SLATEC', 'DPCHIA', &
    'NUMBER OF DATA POINTS LESS THAN TWO', IERR, 1)
  return
!
 5002 CONTINUE
!     INCFD.LT.1 RETURN.
  IERR = -2
  CALL XERMSG ('SLATEC', 'DPCHIA', 'INCREMENT LESS THAN ONE', IERR, 1)
  return
!
 5003 CONTINUE
!     X-ARRAY NOT STRICTLY INCREASING.
  IERR = -3
  CALL XERMSG ('SLATEC', 'DPCHIA', &
    'X-ARRAY NOT STRICTLY INCREASING', IERR, 1)
  return

 5004 CONTINUE
!
!  TROUBLE IN DPCHID.  (SHOULD NEVER OCCUR.)
!
  IERR = -4
  CALL XERMSG ('SLATEC', 'DPCHIA', 'TROUBLE IN DPCHID', IERR, 1)

  return
END FUNCTION DPCHIA






!**************************************************** PRIVATE Level 2





SUBROUTINE XERMSG ( LIBRAR, SUBROU, MESSG, NERR, LEVEL )

!*****************************************************************************80
!
!! XERMSG processes error messages.
!
!  Discussion:
!
!    XERMSG processes a diagnostic message in a manner determined by the
!    value of LEVEL and the current value of the library error control
!    flag, KONTRL.  See subroutine XSETF for details.
!
!    Each of the arguments to XERMSG is input; none will be modified by
!    XERMSG.  A routine may make multiple calls to XERMSG with warning
!    level messages; however, after a call to XERMSG with a recoverable
!    error, the routine should return to the user.  Do not try to call
!    XERMSG with a second recoverable error after the first recoverable
!    error because the error package saves the error number.  The user
!    can retrieve this error number by calling another entry point in
!    the error handling package and then clear the error number when
!    recovering from the error.  Calling XERMSG in succession causes the
!    old error number to be overwritten by the latest error number.
!    This is considered harmless for error numbers associated with
!    warning messages but must not be done for error numbers of serious
!    errors.  After a call to XERMSG with a recoverable error, the user
!    must be given a chance to call NUMXER or XERCLR to retrieve or
!    clear the error number.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Kirby Fong
!
!  Reference:
!
!    Ron Jones, David Kahaner,
!    XERROR, The SLATEC Error Handling Package,
!    Software: Practice and Experience,
!    Volume 13, Number 3, 1983, pages 251-257.
!
!  Parameters:
!
!    LIBRAR   A character constant (or character variable) with the name
!             of the library.  This will be 'SLATEC' for the SLATEC
!             Common Math Library.  The error handling package is
!             general enough to be used by many libraries
!             simultaneously, so it is desirable for the routine that
!             detects and reports an error to identify the library name
!             as well as the routine name.
!
!    SUBROU   A character constant (or character variable) with the name
!             of the routine that detected the error.  Usually it is the
!             name of the routine that is calling XERMSG.  There are
!             some instances where a user callable library routine calls
!             lower level subsidiary routines where the error is
!             detected.  In such cases it may be more informative to
!             supply the name of the routine the user called rather than
!             the name of the subsidiary routine that detected the
!             error.
!
!    MESSG    A character constant (or character variable) with the text
!             of the error or warning message.  In the example below,
!             the message is a character constant that contains a
!             generic message.
!
!                   CALL XERMSG ('SLATEC', 'MMPY',
!                  *'THE ORDER OF THE MATRIX EXCEEDS THE ROW DIMENSION',
!                  *3, 1)
!
!             It is possible (and is sometimes desirable) to generate a
!             specific message--e.g., one that contains actual numeric
!             values.  Specific numeric values can be converted into
!             character strings using formatted WRITE statements into
!             character variables.  This is called standard Fortran
!             internal file I/O and is exemplified in the first three
!             lines of the following example.  You can also catenate
!             substrings of characters to construct the error message.
!             Here is an example showing the use of both writing to
!             an internal file and catenating character strings.
!
!                   CHARACTER*5 CHARN, CHARL
!                   WRITE (CHARN,10) N
!                   WRITE (CHARL,10) LDA
!                10 FORMAT(I5)
!                   CALL XERMSG ('SLATEC', 'MMPY', 'THE ORDER'//CHARN//
!                  *   ' OF THE MATRIX EXCEEDS ITS ROW DIMENSION OF'//
!                  *   CHARL, 3, 1)
!
!             There are two subtleties worth mentioning.  One is that
!             the // for character catenation is used to construct the
!             error message so that no single character constant is
!             continued to the next line.  This avoids confusion as to
!             whether there are trailing blanks at the end of the line.
!             The second is that by catenating the parts of the message
!             as an actual argument rather than encoding the entire
!             message into one large character variable, we avoid
!             having to know how long the message will be in order to
!             declare an adequate length for that large character
!             variable.  XERMSG calls XERPRN to print the message using
!             multiple lines if necessary.  If the message is very long,
!             XERPRN will break it into pieces of 72 characters (as
!             requested by XERMSG) for printing on multiple lines.
!             Also, XERMSG asks XERPRN to prefix each line with ' *  '
!             so that the total line length could be 76 characters.
!             Note also that XERPRN scans the error message backwards
!             to ignore trailing blanks.  Another feature is that
!             the substring '$$' is treated as a new line sentinel
!             by XERPRN.  If you want to construct a multiline
!             message without having to count out multiples of 72
!             characters, just use '$$' as a separator.  '$$'
!             obviously must occur within 72 characters of the
!             start of each line to have its intended effect since
!             XERPRN is asked to wrap around at 72 characters in
!             addition to looking for '$$'.
!
!    NERR     An integer (KIND=ikind) value that is chosen by the library 
!             routine's author.  It must be in the range -99 to 999 (three
!             printable digits).  Each distinct error should have its
!             own error number.  These error numbers should be described
!             in the machine readable documentation for the routine.
!             The error numbers need be unique only within each routine,
!             so it is reasonable for each routine to start enumerating
!             errors from 1 and proceeding to the next integer (KIND=ikind).
!
!    LEVEL    An integer (KIND=ikind) value in the range 0 to 2 that indicates
!             the level (severity) of the error.  Their meanings are
!
!            -1  A warning message.  This is used if it is not clear
!                that there really is an error, but the user's attention
!                may be needed.  An attempt is made to only print this
!                message once.
!
!             0  A warning message.  This is used if it is not clear
!                that there really is an error, but the user's attention
!                may be needed.
!
!             1  A recoverable error.  This is used even if the error is
!                so serious that the routine cannot return any useful
!                answer.  If the user has told the error package to
!                return after recoverable errors, then XERMSG will
!                return to the Library routine which can then return to
!                the user's routine.  The user may also permit the error
!                package to terminate the program upon encountering a
!                recoverable error.
!
!             2  A fatal error.  XERMSG will not return to its caller
!                after it receives a fatal error.  This level should
!                hardly ever be used; it is much better to allow the
!                user a chance to recover.  An example of one of the few
!                cases in which it is permissible to declare a level 2
!                error is a reverse communication Library routine that
!                is likely to be called repeatedly until it integrates
!                across some interval.  If there is a serious error in
!                the input such that another step cannot be taken and
!                the Library routine is called again without the input
!                error having been corrected by the caller, the Library
!                routine will probably be called forever with improper
!                input.  In this case, it is reasonable to declare the
!                error to be fatal.
!
  implicit none

  integer (KIND=ikind) i
!  integer (KIND=ikind) j4save
  integer (KIND=ikind) kdummy
  integer (KIND=ikind) kount
  integer (KIND=ikind) lerr
  integer (KIND=ikind) level
  character (LEN=20) lfirst
  integer (KIND=ikind) lkntrl
  CHARACTER (LEN=*) LIBRAR
  integer (KIND=ikind) llevel
  integer (KIND=ikind) ltemp
  integer (KIND=ikind) maxmes
  character (LEN=*) messg
  integer (KIND=ikind) mkntrl
  integer (KIND=ikind) nerr
  character (LEN=*) SUBROU
  character (LEN=72) temp
  CHARACTER (LEN=8) XLIBR
  character (LEN=8) XSUBR

  LKNTRL = J4SAVE (2, 0, .FALSE.)
  MAXMES = J4SAVE (4, 0, .FALSE.)
!
!  LKNTRL IS A LOCAL COPY OF THE CONTROL FLAG KONTRL.
!  MAXMES IS THE MAXIMUM NUMBER OF TIMES ANY PARTICULAR MESSAGE
!  SHOULD BE PRINTED.
!
!  WE PRINT A FATAL ERROR MESSAGE AND TERMINATE FOR AN ERROR IN
!  CALLING XERMSG.  THE ERROR NUMBER SHOULD BE POSITIVE,
!  AND THE LEVEL SHOULD BE BETWEEN 0 AND 2.
!
  IF (NERR.LT.-9999999 .OR. NERR.GT.99999999 .OR. NERR == 0 .OR. &
    LEVEL.LT.-1 .OR. LEVEL.GT.2) THEN
     CALL XERPRN (' ***', -1, 'FATAL ERROR IN...$$ ' // &
        'XERMSG -- INVALID ERROR NUMBER OR LEVEL$$ '// &
        'JOB ABORT DUE TO FATAL ERROR.', 72)
     CALL XERSVE (' ', ' ', ' ', 0, 0, 0, KDUMMY)
     CALL XERHLT (' ***XERMSG -- INVALID INPUT')
     RETURN
  end if
!
!  RECORD THE MESSAGE.
!
  I = J4SAVE (1, NERR, .TRUE.)
  CALL XERSVE (LIBRAR, SUBROU, MESSG, 1, NERR, LEVEL, KOUNT)
!
!  HANDLE PRINT-ONCE WARNING MESSAGES.
!
  IF (LEVEL == -1 .AND. KOUNT.GT.1) RETURN
!
!  ALLOW TEMPORARY USER OVERRIDE OF THE CONTROL FLAG.
!
  XLIBR  = LIBRAR
  XSUBR  = SUBROU
  LFIRST = MESSG
  LERR   = NERR
  LLEVEL = LEVEL
  CALL XERCNT (XLIBR, XSUBR, LFIRST, LERR, LLEVEL, LKNTRL)

  LKNTRL = MAX(-2, MIN(2,LKNTRL))
  MKNTRL = ABS(LKNTRL)
!
!  SKIP PRINTING IF THE CONTROL FLAG VALUE AS RESET IN XERCNT IS
!  ZERO AND THE ERROR IS NOT FATAL.
!
  IF (LEVEL.LT.2 .AND. LKNTRL == 0) GO TO 30
  IF (LEVEL == 0 .AND. KOUNT.GT.MAXMES) GO TO 30
  IF (LEVEL == 1 .AND. KOUNT.GT.MAXMES .AND. MKNTRL == 1) GO TO 30
  IF (LEVEL == 2 .AND. KOUNT.GT.MAX(1,MAXMES)) GO TO 30
!
!  ANNOUNCE THE NAMES OF THE LIBRARY AND SUBROUTINE BY BUILDING A
!  MESSAGE IN CHARACTER VARIABLE TEMP (NOT EXCEEDING 66 CHARACTERS)
!  AND SENDING IT OUT VIA XERPRN.  PRINT ONLY IF CONTROL FLAG
!  IS NOT ZERO.
!
  IF (LKNTRL .NE. 0) THEN
     TEMP(1:21) = 'MESSAGE FROM ROUTINE '
     I = MIN(LEN(SUBROU), 16)
     TEMP(22:21+I) = SUBROU(1:I)
     TEMP(22+I:33+I) = ' IN LIBRARY '
     LTEMP = 33 + I
     I = MIN(LEN(LIBRAR), 16)
     TEMP(LTEMP+1:LTEMP+I) = LIBRAR (1:I)
     TEMP(LTEMP+I+1:LTEMP+I+1) = '.'
     LTEMP = LTEMP + I + 1
     CALL XERPRN (' ***', -1, TEMP(1:LTEMP), 72)
  end if
!
!  IF LKNTRL IS POSITIVE, PRINT AN INTRODUCTORY LINE BEFORE
!  PRINTING THE MESSAGE.  THE INTRODUCTORY LINE TELLS THE CHOICE
!  FROM EACH OF THE FOLLOWING THREE OPTIONS.
!  1.  LEVEL OF THE MESSAGE
!         'INFORMATIVE MESSAGE'
!         'POTENTIALLY RECOVERABLE ERROR'
!         'FATAL ERROR'
!  2.  WHETHER CONTROL FLAG WILL ALLOW PROGRAM TO CONTINUE
!         'PROG CONTINUES'
!         'PROG ABORTED'
!  3.  WHETHER OR NOT A TRACEBACK WAS REQUESTED.  (THE TRACEBACK
!      MAY NOT BE IMPLEMENTED AT SOME SITES, SO THIS ONLY TELLS
!      WHAT WAS REQUESTED, NOT WHAT WAS DELIVERED.)
!         'TRACEBACK REQUESTED'
!         'TRACEBACK NOT REQUESTED'
!  NOTICE THAT THE LINE INCLUDING FOUR PREFIX CHARACTERS WILL NOT
!  EXCEED 74 CHARACTERS.
!  WE SKIP THE NEXT BLOCK IF THE INTRODUCTORY LINE IS NOT NEEDED.
!
  IF (LKNTRL .GT. 0) THEN
!
!  THE FIRST PART OF THE MESSAGE TELLS ABOUT THE LEVEL.
!
     IF (LEVEL .LE. 0) THEN
        TEMP(1:20) = 'INFORMATIVE MESSAGE,'
        LTEMP = 20
     ELSEIF (LEVEL == 1) THEN
        TEMP(1:30) = 'POTENTIALLY RECOVERABLE ERROR,'
        LTEMP = 30
     ELSE
        TEMP(1:12) = 'FATAL ERROR,'
        LTEMP = 12
     end if
!
!  THEN WHETHER THE PROGRAM WILL CONTINUE.
!
     IF ((MKNTRL == 2 .AND. LEVEL.GE.1) .OR. &
         (MKNTRL == 1 .AND. LEVEL == 2)) THEN
        TEMP(LTEMP+1:LTEMP+14) = ' PROG ABORTED,'
        LTEMP = LTEMP + 14
     ELSE
        TEMP(LTEMP+1:LTEMP+16) = ' PROG CONTINUES,'
        LTEMP = LTEMP + 16
     end if
!
!  FINALLY TELL WHETHER THERE SHOULD BE A TRACEBACK.
!
     IF (LKNTRL .GT. 0) THEN
        TEMP(LTEMP+1:LTEMP+20) = ' TRACEBACK REQUESTED'
        LTEMP = LTEMP + 20
     ELSE
        TEMP(LTEMP+1:LTEMP+24) = ' TRACEBACK NOT REQUESTED'
        LTEMP = LTEMP + 24
     end if
     CALL XERPRN (' ***', -1, TEMP(1:LTEMP), 72)
  end if
!
!  NOW SEND OUT THE MESSAGE.
!
  CALL XERPRN (' *  ', -1, MESSG, 72)
!
!  IF LKNTRL IS POSITIVE, WRITE THE ERROR NUMBER AND REQUEST A
!  TRACEBACK.
!
  IF (LKNTRL .GT. 0) THEN
     WRITE (TEMP, '(''ERROR NUMBER = '', I8)') NERR
     DO I=16,22
        IF (TEMP(I:I) .NE. ' ') GO TO 20
     end do

   20    continue

     CALL XERPRN (' *  ', -1, TEMP(1:15) // TEMP(I:23), 72)
     CALL FDUMP
  end if
!
!  IF LKNTRL IS NOT ZERO, PRINT A BLANK LINE AND AN END OF MESSAGE.
!
  IF (LKNTRL .NE. 0) THEN
     CALL XERPRN (' *  ', -1, ' ', 72)
     CALL XERPRN (' ***', -1, 'END OF MESSAGE', 72)
     CALL XERPRN ('    ',  0, ' ', 72)
  end if
!
!  IF THE ERROR IS NOT FATAL OR THE ERROR IS RECOVERABLE AND THE
!  CONTROL FLAG IS SET FOR RECOVERY, THEN RETURN.
!
   30 continue

   IF (LEVEL.LE.0 .OR. (LEVEL == 1 .AND. MKNTRL.LE.1)) RETURN
!
!  THE PROGRAM WILL BE STOPPED DUE TO AN UNRECOVERED ERROR OR A
!  FATAL ERROR.  PRINT THE REASON FOR THE ABORT AND THE ERROR
!  SUMMARY IF THE CONTROL FLAG AND THE MAXIMUM ERROR COUNT PERMIT.
!
  IF (LKNTRL.GT.0 .AND. KOUNT.LT.MAX(1,MAXMES)) THEN
     IF (LEVEL == 1) THEN
        CALL XERPRN (' ***', -1, 'JOB ABORT DUE TO UNRECOVERED ERROR.', 72)
     ELSE
        CALL XERPRN(' ***', -1, 'JOB ABORT DUE TO FATAL ERROR.', 72)
     end if
     CALL XERSVE (' ', ' ', ' ', -1, 0, 0, KDUMMY)
     CALL XERHLT (' ')
  ELSE
     CALL XERHLT (MESSG)
  end if

  RETURN
END SUBROUTINE XERMSG

FUNCTION DPCHDF ( K, X, S, IERR )

!*****************************************************************************80
!
!! DPCHDF computes divided differences for DPCHCE and DPCHSP.
!
!  Discussion:
!
!    Uses a divided difference formulation to compute a K-point approx-
!    imation to the derivative at X(K) based on the data in X and S.
!
!    Called by DPCHCE and DPCHSP to compute 3- and 4-point boundary
!    derivative approximations.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Fred Fritsch
!
!  Reference:
!
!    Carl deBoor,
!    A Practical Guide to Splines,
!    Springer, 2001,
!    ISBN: 0387953663,
!    LC: QA1.A647.v27.
!
!  Parameters:
!
!     On input:
!        K      is the order of the desired derivative approximation.
!               K must be at least 3 (error return if not).
!        X      contains the K values of the independent variable.
!               X need not be ordered, but the values **MUST** be
!               distinct.  (Not checked here.)
!        S      contains the associated slope values:
!                  S(I) = (F(I+1)-F(I))/(X(I+1)-X(I)), I=1(1)K-1.
!               (Note that S need only be of length K-1.)
!
!     On return:
!        S      will be destroyed.
!        IERR   will be set to -1 if K.LT.2 .
!        DPCHDF  will be set to the desired derivative approximation if
!               IERR=0 or to zero if IERR=-1.
!
  implicit none

  integer (KIND=ikind)  K

  real (KIND=rkind) dpchdf
  integer (KIND=ikind) i
  integer (KIND=ikind) ierr
  integer (KIND=ikind) j
  real (KIND=rkind) s(k)
  real (KIND=rkind) value
  real (KIND=rkind)  X(K)

  ierr = 0
!
!  CHECK FOR LEGAL VALUE OF K.
!
  IF ( K .LT. 3 ) then
    IERR = -1
    CALL XERMSG ('SLATEC', 'DPCHDF', 'K LESS THAN THREE', IERR, 1)
    DPCHDF = 0.0_rkind
    return
  end if
!
!  COMPUTE COEFFICIENTS OF INTERPOLATING POLYNOMIAL.
!
  DO J = 2, K-1
    DO I = 1, K-J
      S(I) = (S(I+1)-S(I))/(X(I+J)-X(I))
    end do
  end do
!
!  EVALUATE DERIVATIVE AT X(K).
!
  VALUE = S(1)
  DO I = 2, K-1
    VALUE = S(I) + VALUE*(X(K)-X(I))
  end do

  DPCHDF = VALUE

  RETURN
END FUNCTION DPCHDF

FUNCTION DPCHST (ARG1, ARG2)

!*****************************************************************************80
!
!! DPCHST: carry out a sign test.
!
!  Discussion:
!
!    The object is to do this without multiplying ARG1*ARG2, to avoid
!    possible over/underflow problems.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Fred Fritsch
!
!     Returns:
!        -1. if ARG1 and ARG2 are of opposite sign.
!         0. if either argument is zero.
!        +1. if ARG1 and ARG2 are of the same sign.
!
  implicit none

  real (KIND=rkind)  ARG1, ARG2
  real (KIND=rkind) dpchst

  DPCHST = SIGN ( 1.0_rkind, ARG1 ) * SIGN ( 1.0_rkind, ARG2 )

  IF ((ARG1 == 0.0_rkind) .OR. (ARG2 == 0.0_rkind)) then
    DPCHST = 0.0_rkind
  end if

  RETURN
END FUNCTION DPCHST

FUNCTION DPCHID ( N, X, F, D, INCFD, SKIP, IA, IB, IERR )

!*****************************************************************************80
!
!! DPCHID: integral of a piecewise cubic Hermite function between data points.
!
!  Discussion:
!
!    Evaluate the definite integral of a piecewise cubic
!    Hermite function over an interval whose endpoints are data
!    points.
!
!    Evaluates the definite integral of the cubic Hermite function
!    defined by  N, X, F, D  over the interval [X(IA), X(IB)].
!
!    To provide compatibility with DPCHIM and DPCHIC, includes an
!    increment between successive values of the F- and D-arrays.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Fred Fritsch
!
!  Calling sequence:
!
!        PARAMETER  (INCFD = ...)
!        integer (KIND=ikind)  N, IA, IB, IERR
!        real (KIND=rkind)  X(N), F(INCFD,N), D(INCFD,N)
!        LOGICAL  SKIP
!
!        VALUE = DPCHID (N, X, F, D, INCFD, SKIP, IA, IB, IERR)
!
!  Parameters:
!
!     VALUE -- (output) value of the requested integral.
!
!     N -- (input) number of data points.  (Error return if N.LT.2 .)
!
!     X -- (input) real*8 array of independent variable values.  The
!           elements of X must be strictly increasing:
!                X(I-1) .LT. X(I),  I = 2(1)N.
!           (Error return if not.)
!
!     F -- (input) real*8 array of function values.  F(1+(I-1)*INCFD) is
!           the value corresponding to X(I).
!
!     D -- (input) real*8 array of derivative values.  D(1+(I-1)*INCFD)
!           is the value corresponding to X(I).
!
!     INCFD -- (input) increment between successive values in F and D.
!           (Error return if  INCFD.LT.1 .)
!
!     SKIP -- (input/output) logical variable which should be set to
!           .TRUE. if the user wishes to skip checks for validity of
!           preceding parameters, or to .FALSE. otherwise.
!           This will save time in case these checks have already
!           been performed (say, in DPCHIM or DPCHIC).
!           SKIP will be set to .TRUE. on return with IERR = 0 or -4.
!
!     IA,IB -- (input) indices in X-array for the limits of integration.
!           both must be in the range [1,N].  (Error return if not.)
!           No restrictions on their relative values.
!
!     IERR -- (output) error flag.
!           Normal return:
!              IERR = 0  (no errors).
!           "Recoverable" errors:
!              IERR = -1  if N.LT.2 .
!              IERR = -2  if INCFD.LT.1 .
!              IERR = -3  if the X-array is not strictly increasing.
!              IERR = -4  if IA or IB is out of range.
!                (VALUE will be zero in any of these cases.)
!               NOTE:  The above errors are checked in the order listed,
!                   and following arguments have **NOT** been validated.
!
  implicit none

  real (KIND=rkind) dpchid
  integer (KIND=ikind)  N, INCFD, IA, IB, IERR
  real (KIND=rkind)  X(*), F(INCFD,*), D(INCFD,*)
  LOGICAL  SKIP
  integer (KIND=ikind)  I, IUP, LOW
  real (KIND=rkind)  H, HALF, SIX, SUM, VALUE
  SAVE HALF, SIX
!
!  INITIALIZE.
!
  DATA HALF/.5D0/, SIX/6.D0/

  VALUE = 0.0_rkind
!
!  CHECK ARGUMENTS.
!
  IF ( .not. SKIP ) then
    IF ( N.LT.2 )  GO TO 5001
    IF ( INCFD.LT.1 )  GO TO 5002
    DO I = 2, N
      IF ( X(I).LE.X(I-1) )  GO TO 5003
    end do
  end if

  skip = .true.
!
!  FUNCTION DEFINITION IS OK, GO ON.
!
  IF ((IA.LT.1) .OR. (IA.GT.N))  GO TO 5004
  IF ((IB.LT.1) .OR. (IB.GT.N))  GO TO 5004
  IERR = 0
!
!  COMPUTE INTEGRAL VALUE.
!
  IF (IA .NE. IB)  THEN
     LOW = MIN(IA, IB)
     IUP = MAX(IA, IB) - 1
     SUM = 0.0_rkind
     DO I = LOW, IUP
        H = X(I+1) - X(I)
        SUM = SUM + H*( (F(1,I) + F(1,I+1)) + &
                       (D(1,I) - D(1,I+1))*(H/SIX) )
     end do
     VALUE = HALF * SUM
     IF (IA .GT. IB)  VALUE = -VALUE
  end if

  DPCHID = VALUE

  RETURN
!
!  ERROR RETURNS.
!
 5001 CONTINUE
!
!  N.LT.2 RETURN.
!
  IERR = -1
  CALL XERMSG ('SLATEC', 'DPCHID', &
    'NUMBER OF DATA POINTS LESS THAN TWO', IERR, 1)
  return

 5002 CONTINUE
!     INCFD.LT.1 RETURN.
  IERR = -2
  CALL XERMSG ('SLATEC', 'DPCHID', 'INCREMENT LESS THAN ONE', IERR, 1)
  return

 5003 CONTINUE
!     X-ARRAY NOT STRICTLY INCREASING.
  IERR = -3
  CALL XERMSG ('SLATEC', 'DPCHID', &
    'X-ARRAY NOT STRICTLY INCREASING', IERR, 1)
  return

 5004 CONTINUE
!     IA OR IB OUT OF RANGE RETURN.
  IERR = -4
  CALL XERMSG ('SLATEC', 'DPCHID', 'IA OR IB OUT OF RANGE', IERR, 1)

  return
END FUNCTION DPCHID

FUNCTION DCHFIE ( X1, X2, F1, F2, D1, D2, A, B )

!*****************************************************************************80
!
!! DCHFIE evaluates the integral of a single cubic for DPCHIA.
!
!  Discussion:
!
!    Called by DPCHIA to evaluate the integral of a single cubic (in
!    Hermite form) over an arbitrary interval (A,B).
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Fred Fritsch
!
!  Calling sequence:
!
!        real (KIND=rkind)  X1, X2, F1, F2, D1, D2, A, B
!        real (KIND=rkind)  VALUE, DCHFIE
!
!        VALUE = DCHFIE (X1, X2, F1, F2, D1, D2, A, B)
!
!  Parameters:
!
!     VALUE -- (output) value of the requested integral.
!
!     X1,X2 -- (input) endpoints if interval of definition of cubic.
!
!     F1,F2 -- (input) function values at the ends of the interval.
!
!     D1,D2 -- (input) derivative values at the ends of the interval.
!
!     A,B -- (input) endpoints of interval of integration.
!
  implicit none

  real (KIND=rkind) dchfie
  real (KIND=rkind)  X1, X2, F1, F2, D1, D2, A, B
  real (KIND=rkind)  DTERM, FTERM, H, HALF, PHIA1, PHIA2
  real (KIND=rkind)  PHIB1, PHIB2, PSIA1, PSIA2, PSIB1, PSIB2, SIX, TA1, TA2
  real (KIND=rkind)  TB1, TB2, UA1, UA2, UB1, UB2

  SAVE HALF, SIX
!
!  INITIALIZE.
!
  DATA  HALF/.5D0/, SIX/6.D0/

  IF (X1 == X2)  THEN

     DCHFIE = 0.0_rkind

  ELSE

     H = X2 - X1
     TA1 = (A - X1) / H
     TA2 = (X2 - A) / H
     TB1 = (B - X1) / H
     TB2 = (X2 - B) / H

     UA1 = TA1**3
     PHIA1 = UA1 * ( 2.0_rkind - TA1)
     PSIA1 = UA1 * ( 3.0_rkind *TA1 - 4.0_rkind )
     UA2 = TA2**3
     PHIA2 =  UA2 * ( 2.0_rkind - TA2)
     PSIA2 = -UA2 * ( 3.0_rkind *TA2 - 4.0_rkind )

     UB1 = TB1**3
     PHIB1 = UB1 * ( 2.0_rkind - TB1)
     PSIB1 = UB1 * ( 3.0_rkind *TB1 - 4.0_rkind )
     UB2 = TB2**3
     PHIB2 =  UB2 * ( 2.0_rkind - TB2)
     PSIB2 = -UB2 * ( 3.0_rkind *TB2 - 4.0_rkind )

     FTERM =   F1*(PHIA2 - PHIB2) + F2*(PHIB1 - PHIA1)
     DTERM = ( D1*(PSIA2 - PSIB2) + D2*(PSIB1 - PSIA1) )*(H/SIX)

     DCHFIE = (HALF*H) * (FTERM + DTERM)

  end if

  RETURN
END FUNCTION DCHFIE






!*********************************************** PRIVATE Level 3






FUNCTION J4SAVE ( IWHICH, IVALUE, ISET )

!*****************************************************************************80
!
!! J4SAVE saves or recalls global variables needed by the error handler.
!
!  Discussion:
!
!    J4SAVE saves and recalls several global variables needed
!    by the library error handling routines.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Ron Jones
!
!  Reference:
!
!    Ron Jones, David Kahaner,
!    XERROR, The SLATEC Error Handling Package,
!    Software: Practice and Experience,
!    Volume 13, Number 3, 1983, pages 251-257.
!
!  Parameters:
!
!      --Input--
!        IWHICH - Index of item desired.
!                = 1 Refers to current error number.
!                = 2 Refers to current error control flag.
!                = 3 Refers to current unit number to which error
!                    messages are to be sent.  (0 means use standard.)
!                = 4 Refers to the maximum number of times any
!                     message is to be printed (as set by XERMAX).
!                = 5 Refers to the total number of units to which
!                     each error message is to be written.
!                = 6 Refers to the 2nd unit for error messages
!                = 7 Refers to the 3rd unit for error messages
!                = 8 Refers to the 4th unit for error messages
!                = 9 Refers to the 5th unit for error messages
!        IVALUE - The value to be set for the IWHICH-th parameter,
!                 if ISET is .TRUE. .
!        ISET   - If ISET=.TRUE., the IWHICH-th parameter will BE
!                 given the value, IVALUE.  If ISET=.FALSE., the
!                 IWHICH-th parameter will be unchanged, and IVALUE
!                 is a dummy parameter.
!      --Output--
!        The (old) value of the IWHICH-th parameter will be returned
!        in the function value, J4SAVE.
!
  implicit none

  integer (KIND=ikind) IPARAM(9)
  logical iset
  integer (KIND=ikind) ivalue
  integer (KIND=ikind) iwhich
  integer (KIND=ikind) j4save

  SAVE IPARAM

  DATA IPARAM(1),IPARAM(2),IPARAM(3),IPARAM(4)/0,2,0,10/
  DATA IPARAM(5)/1/
  DATA IPARAM(6),IPARAM(7),IPARAM(8),IPARAM(9)/0,0,0,0/

  J4SAVE = IPARAM(IWHICH)

  IF ( ISET ) then
    IPARAM(IWHICH) = IVALUE
  end if

  RETURN
END FUNCTION J4SAVE

SUBROUTINE XERPRN ( PREFIX, NPREF, MESSG, NWRAP )

!*****************************************************************************80
!
!! XERPRN prints error messages from XERMSG.
!
!  Discussion:
!
!    This routine sends one or more lines to each of the (up to five)
!    logical units to which error messages are to be sent.  This routine
!    is called several times by XERMSG, sometimes with a single line to
!    print and sometimes with a (potentially very long) message that may
!    wrap around into multiple lines.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Kirby Fong
!
!  Reference:
!
!    Ron Jones, David Kahaner,
!    XERROR, The SLATEC Error Handling Package,
!    Software: Practice and Experience,
!    Volume 13, Number 3, 1983, pages 251-257.
!
!  Parameters:
!
! PREFIX  Input argument of type CHARACTER.  This argument contains
!         characters to be put at the beginning of each line before
!         the body of the message.  No more than 16 characters of
!         PREFIX will be used.
!
! NPREF   Input argument of type integer (KIND=ikind).  This argument is the 
!         number of characters to use from PREFIX.  If it is negative, the
!         intrinsic function LEN is used to determine its length.  If
!         it is zero, PREFIX is not used.  If it exceeds 16 or if
!         LEN(PREFIX) exceeds 16, only the first 16 characters will be
!         used.  If NPREF is positive and the length of PREFIX is less
!         than NPREF, a copy of PREFIX extended with blanks to length
!         NPREF will be used.
!
! MESSG   Input argument of type CHARACTER.  This is the text of a
!         message to be printed.  If it is a long message, it will be
!         broken into pieces for printing on multiple lines.  Each line
!         will start with the appropriate prefix and be followed by a
!         piece of the message.  NWRAP is the number of characters per
!         piece; that is, after each NWRAP characters, we break and
!         start a new line.  In addition the characters '$$' embedded
!         in MESSG are a sentinel for a new line.  The counting of
!         characters up to NWRAP starts over for each new line.  The
!         value of NWRAP typically used by XERMSG is 72 since many
!         older error messages in the SLATEC Library are laid out to
!         rely on wrap-around every 72 characters.
!
! NWRAP   Input argument of type integer (KIND=ikind).  This gives the maximum 
!         size piece into which to break MESSG for printing on multiple
!         lines.  An embedded '$$' ends a line, and the count restarts
!         at the following character.  If a line break does not occur
!         on a blank (it would split a word) that word is moved to the
!         next line.  Values of NWRAP less than 16 will be treated as
!         16.  Values of NWRAP greater than 132 will be treated as 132.
!         The actual line length will be NPREF + NWRAP after NPREF has
!         been adjusted to fall between 0 and 16 and NWRAP has been
!         adjusted to fall between 16 and 132.
!
  implicit none

  CHARACTER(LEN=148) CBUFF
  integer (KIND=ikind) i
!  integer (KIND=ikind) i1mach
  integer (KIND=ikind) idelta
  integer (KIND=ikind) IU(5)
  integer (KIND=ikind) lenmsg
  integer (KIND=ikind) lpiece
  integer (KIND=ikind) lpref
  integer (KIND=ikind) lwrap
  character (LEN=*) messg
  integer (KIND=ikind) n
  CHARACTER(LEN=2) NEWLIN
  PARAMETER (NEWLIN = '$$')
  integer (KIND=ikind) nextc
  integer (KIND=ikind) npref
  integer (KIND=ikind) NUNIT
  integer (KIND=ikind) nwrap
  CHARACTER(LEN=*) PREFIX

  CALL XGETUA(IU,NUNIT)
!
!  A ZERO VALUE FOR A LOGICAL UNIT NUMBER MEANS TO USE THE STANDARD
!  ERROR MESSAGE UNIT INSTEAD.  I1MACH(4) RETRIEVES THE STANDARD
!  ERROR MESSAGE UNIT.
!
  N = I1MACH(4)
  DO I=1,NUNIT
     IF (IU(I) == 0) IU(I) = N
  end do
!
!  LPREF IS THE LENGTH OF THE PREFIX.  THE PREFIX IS PLACED AT THE
!  BEGINNING OF CBUFF, THE CHARACTER BUFFER, AND KEPT THERE DURING
!  THE REST OF THIS ROUTINE.
!
  IF ( NPREF .LT. 0 ) THEN
     LPREF = LEN(PREFIX)
  ELSE
     LPREF = NPREF
  end if

  LPREF = MIN(16, LPREF)
  IF (LPREF .NE. 0) CBUFF(1:LPREF) = PREFIX
!
!  LWRAP IS THE MAXIMUM NUMBER OF CHARACTERS WE WANT TO TAKE AT ONE
!  TIME FROM MESSG TO PRINT ON ONE LINE.
!
  LWRAP = MAX(16, MIN(132, NWRAP))
!
!  SET LENMSG TO THE LENGTH OF MESSG, IGNORE ANY TRAILING BLANKS.
!
  LENMSG = LEN(MESSG)
  N = LENMSG
  DO I=1,N
     IF (MESSG(LENMSG:LENMSG) .NE. ' ') GO TO 30
     LENMSG = LENMSG - 1
  end do
   30 CONTINUE
!
!  IF THE MESSAGE IS ALL BLANKS, THEN PRINT ONE BLANK LINE.
!
  IF (LENMSG == 0) THEN
     CBUFF(LPREF+1:LPREF+1) = ' '
     DO I=1,NUNIT
        WRITE(IU(I), '(A)') CBUFF(1:LPREF+1)
     end do
     RETURN
  end if
!
!  SET NEXTC TO THE POSITION IN MESSG WHERE THE NEXT SUBSTRING
!  STARTS.  FROM THIS POSITION WE SCAN FOR THE NEW LINE SENTINEL.
!  WHEN NEXTC EXCEEDS LENMSG, THERE IS NO MORE TO PRINT.
!  WE LOOP BACK TO LABEL 50 UNTIL ALL PIECES HAVE BEEN PRINTED.
!
!  WE LOOK FOR THE NEXT OCCURRENCE OF THE NEW LINE SENTINEL.  THE
!  INDEX INTRINSIC FUNCTION RETURNS ZERO IF THERE IS NO OCCURRENCE
!  OR IF THE LENGTH OF THE FIRST ARGUMENT IS LESS THAN THE LENGTH
!  OF THE SECOND ARGUMENT.
!
!  THERE ARE SEVERAL CASES WHICH SHOULD BE CHECKED FOR IN THE
!  FOLLOWING ORDER.  WE ARE ATTEMPTING TO SET LPIECE TO THE NUMBER
!  OF CHARACTERS THAT SHOULD BE TAKEN FROM MESSG STARTING AT
!  POSITION NEXTC.
!
!  LPIECE == 0   THE NEW LINE SENTINEL DOES NOT OCCUR IN THE
!                REMAINDER OF THE CHARACTER STRING.  LPIECE
!                SHOULD BE SET TO LWRAP OR LENMSG+1-NEXTC,
!                WHICHEVER IS LESS.
!
!  LPIECE == 1   THE NEW LINE SENTINEL STARTS AT MESSG(NEXTC:
!                NEXTC).  LPIECE IS EFFECTIVELY ZERO, AND WE
!                PRINT NOTHING TO AVOID PRODUCING UNNECESSARY
!                BLANK LINES.  THIS TAKES CARE OF THE SITUATION
!                WHERE THE LIBRARY ROUTINE HAS A MESSAGE OF
!                EXACTLY 72 CHARACTERS FOLLOWED BY A NEW LINE
!                SENTINEL FOLLOWED BY MORE CHARACTERS.  NEXTC
!                SHOULD BE INCREMENTED BY 2.
!
!  LPIECE .GT. LWRAP+1  REDUCE LPIECE TO LWRAP.
!
!  ELSE          THIS LAST CASE MEANS 2 .LE. LPIECE .LE. LWRAP+1
!                RESET LPIECE = LPIECE-1.  NOTE THAT THIS
!                PROPERLY HANDLES THE END CASE WHERE LPIECE  == 
!                LWRAP+1.  THAT IS, THE SENTINEL FALLS EXACTLY
!                AT THE END OF A LINE.
!
  NEXTC = 1
   50 LPIECE = INDEX(MESSG(NEXTC:LENMSG), NEWLIN)
  IF (LPIECE == 0) THEN
!
!  THERE WAS NO NEW LINE SENTINEL FOUND.
!
     IDELTA = 0
     LPIECE = MIN(LWRAP, LENMSG+1-NEXTC)
     IF (LPIECE .LT. LENMSG+1-NEXTC) THEN
        DO I=LPIECE+1,2,-1
           IF (MESSG(NEXTC+I-1:NEXTC+I-1) == ' ') THEN
              LPIECE = I-1
              IDELTA = 1
              GOTO 54
           end if
        end do
     end if
   54    continue

     CBUFF(LPREF+1:LPREF+LPIECE) = MESSG(NEXTC:NEXTC+LPIECE-1)
     NEXTC = NEXTC + LPIECE + IDELTA
  ELSEIF (LPIECE == 1) THEN
!
!  WE HAVE A NEW LINE SENTINEL AT MESSG(NEXTC:NEXTC+1).
!  DON'T PRINT A BLANK LINE.
!
     NEXTC = NEXTC + 2
     GO TO 50
  ELSEIF (LPIECE .GT. LWRAP+1) THEN
!
!  LPIECE SHOULD BE SET DOWN TO LWRAP.
!
     IDELTA = 0
     LPIECE = LWRAP
     DO I=LPIECE+1,2,-1
        IF (MESSG(NEXTC+I-1:NEXTC+I-1) == ' ') THEN
           LPIECE = I-1
           IDELTA = 1
           GOTO 58
        end if
     end do
   58    continue
     CBUFF(LPREF+1:LPREF+LPIECE) = MESSG(NEXTC:NEXTC+LPIECE-1)
     NEXTC = NEXTC + LPIECE + IDELTA
  ELSE
!
!  IF WE ARRIVE HERE, IT MEANS 2 .LE. LPIECE .LE. LWRAP+1.
!  WE SHOULD DECREMENT LPIECE BY ONE.
!
     LPIECE = LPIECE - 1
     CBUFF(LPREF+1:LPREF+LPIECE) = MESSG(NEXTC:NEXTC+LPIECE-1)
     NEXTC  = NEXTC + LPIECE + 2
  end if
!
!  PRINT
!
  DO I=1,NUNIT
     WRITE(IU(I), '(A)') CBUFF(1:LPREF+LPIECE)
  end do

  IF (NEXTC .LE. LENMSG) GO TO 50

  RETURN
END SUBROUTINE XERPRN

SUBROUTINE XERSVE ( LIBRAR, SUBROU, MESSG, KFLAG, NERR, LEVEL, ICOUNT )

!*****************************************************************************80
!
!! XERSVE records that an error has occurred.
!
!  Discussion:
!
!    Record that this error occurred and possibly dump and clear the
!    tables.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Ron Jones
!
!  Reference:
!
!    Ron Jones, David Kahaner,
!    XERROR, The SLATEC Error Handling Package,
!    Software: Practice and Experience,
!    Volume 13, Number 3, 1983, pages 251-257.
!
! *Usage:
!
!        integer (KIND=ikind)  KFLAG, NERR, LEVEL, ICOUNT
!        CHARACTER * (len) LIBRAR, SUBROU, MESSG
!
!        CALL XERSVE (LIBRAR, SUBROU, MESSG, KFLAG, NERR, LEVEL, ICOUNT)
!
!  Parameters:
!
!        LIBRAR :IN    is the library that the message is from.
!        SUBROU :IN    is the subroutine that the message is from.
!        MESSG  :IN    is the message to be saved.
!        KFLAG  :IN    indicates the action to be performed.
!                      when KFLAG > 0, the message in MESSG is saved.
!                      when KFLAG=0 the tables will be dumped and
!                      cleared.
!                      when KFLAG < 0, the tables will be dumped and
!                      not cleared.
!        NERR   :IN    is the error number.
!        LEVEL  :IN    is the error severity.
!        ICOUNT :OUT   the number of times this message has been seen,
!                      or zero if the table has overflowed and does not
!                      contain this message specifically.  When KFLAG=0,
!                      ICOUNT will not be altered.
!
  implicit none

  integer (KIND=ikind) lentab
  PARAMETER (LENTAB=10)

  integer (KIND=ikind) i
!  integer (KIND=ikind) i1mach
  integer (KIND=ikind) icount
  integer (KIND=ikind) iunit
  integer (KIND=ikind) kflag
  integer (KIND=ikind) kount(lentab)
  integer (KIND=ikind) kountx
  integer (KIND=ikind) kunit
  integer (KIND=ikind) level
  integer (KIND=ikind) levtab(lentab)
  CHARACTER(LEN=8) LIB
  CHARACTER(LEN=8)  LIBTAB(LENTAB)
  CHARACTER(LEN=*) LIBRAR
  integer (KIND=ikind) LUN(5)
  CHARACTER(LEN=20) MES
  CHARACTER(LEN=*) MESSG
  CHARACTER(LEN=20) MESTAB(LENTAB)
  integer (KIND=ikind) nerr
  integer (KIND=ikind) nertab(lentab)
  integer (KIND=ikind) nmsg
  integer (KIND=ikind) nunit
  CHARACTER(LEN=8) SUB
  CHARACTER(LEN=*) SUBROU
  CHARACTER(LEN=8) SUBTAB(LENTAB)

  SAVE LIBTAB, SUBTAB, MESTAB, NERTAB, LEVTAB, KOUNT, KOUNTX, NMSG

  DATA KOUNTX/0/, NMSG/0/

  IF (KFLAG.LE.0) THEN
!
!  Dump the table.
!
     IF (NMSG == 0) RETURN
!
!  Print to each unit.
!
     CALL XGETUA (LUN, NUNIT)

     DO KUNIT = 1,NUNIT
        IUNIT = LUN(KUNIT)
        IF (IUNIT == 0) IUNIT = I1MACH(4)
!
!  Print the table header.
!
        WRITE (IUNIT,9000)
!
!  Print body of table.
!
        DO I = 1,NMSG
           WRITE (IUNIT,9010) LIBTAB(I), SUBTAB(I), MESTAB(I), &
             NERTAB(I),LEVTAB(I),KOUNT(I)
        end do
!
!  Print number of other errors.
!
        IF (KOUNTX.NE.0) WRITE (IUNIT,9020) KOUNTX
        WRITE (IUNIT,9030)

     end do
!
!  Clear the error tables.
!
     IF (KFLAG == 0) THEN
        NMSG = 0
        KOUNTX = 0
     end if
  ELSE
!
!  PROCESS A MESSAGE.
!  SEARCH FOR THIS MESSG, OR ELSE AN EMPTY SLOT FOR THIS MESSG,
!  OR ELSE DETERMINE THAT THE ERROR TABLE IS FULL.
!
     LIB = LIBRAR
     SUB = SUBROU
     MES = MESSG
     DO I = 1,NMSG
        IF (LIB == LIBTAB(I) .AND. SUB == SUBTAB(I) .AND. &
           MES == MESTAB(I) .AND. NERR == NERTAB(I) .AND. &
           LEVEL == LEVTAB(I)) THEN
              KOUNT(I) = KOUNT(I) + 1
              ICOUNT = KOUNT(I)
              RETURN
        end if
     end do

     IF (NMSG.LT.LENTAB) THEN
!
!  Empty slot found for new message.
!
        NMSG = NMSG + 1
        LIBTAB(I) = LIB
        SUBTAB(I) = SUB
        MESTAB(I) = MES
        NERTAB(I) = NERR
        LEVTAB(I) = LEVEL
        KOUNT (I) = 1
        ICOUNT    = 1
     ELSE
!
!  Table is full.
!
        KOUNTX = KOUNTX+1
        ICOUNT = 0
     end if
  end if
  RETURN
!
!     Formats.
!
 9000 FORMAT ('0          ERROR MESSAGE SUMMARY' / &
     ' LIBRARY    SUBROUTINE MESSAGE START             NERR', &
     '     LEVEL     COUNT')
 9010 FORMAT (1X,A,3X,A,3X,A,3I10)
 9020 FORMAT ('0OTHER ERRORS NOT INDIVIDUALLY TABULATED = ', I10)
 9030 FORMAT (1X)
END SUBROUTINE XERSVE

SUBROUTINE XERHLT ( MESSG )

!*****************************************************************************80
!
!! XERHLT halts program execution after a fatal error.
!
!  Discussion:
!
!    XERHLT aborts the execution of the program.
!    The error message causing the abort is given in the calling
!    sequence, in case one needs it for printing on a dayfile,
!    for example.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Ron Jones
!
!  Reference:
!
!    Ron Jones, David Kahaner,
!    XERROR, The SLATEC Error Handling Package,
!    Software: Practice and Experience,
!    Volume 13, Number 3, 1983, pages 251-257.
!
!  Parameters:
!
!    MESSG is as in XERMSG.
!
  implicit none

  CHARACTER ( len = * ) MESSG

  STOP 1
END SUBROUTINE XERHLT

SUBROUTINE XERCNT ( LIBRAR, SUBROU, MESSG, NERR, LEVEL, KONTRL )

!*****************************************************************************80
!
!! XERCNT allows user control over handling of errors.
!
!  Discussion:
!
!    Allows user control over handling of individual errors.
!    Just after each message is recorded, but before it is
!    processed any further (i.e., before it is printed or
!    a decision to abort is made), a call is made to XERCNT.
!    If the user has provided his own version of XERCNT, he
!    can then override the value of KONTROL used in processing
!    this message by redefining its value.
!    KONTRL may be set to any value from -2 to 2.
!    The meanings for KONTRL are the same as in XSETF, except
!    that the value of KONTRL changes only for this message.
!    If KONTRL is set to a value outside the range from -2 to 2,
!    it will be moved back into that range.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Ron Jones
!
!  Reference:
!
!    Ron Jones, David Kahaner,
!    XERROR, The SLATEC Error Handling Package,
!    Software: Practice and Experience,
!    Volume 13, Number 3, 1983, pages 251-257.
!
!  Parameters:
!
!      --Input--
!        LIBRAR - the library that the routine is in.
!        SUBROU - the subroutine that XERMSG is being called from
!        MESSG  - the first 20 characters of the error message.
!        NERR   - same as in the call to XERMSG.
!        LEVEL  - same as in the call to XERMSG.
!        KONTRL - the current value of the control flag as set
!                 by a call to XSETF.
!
!      --Output--
!        KONTRL - the new value of KONTRL.  If KONTRL is not
!                 defined, it will remain at its original value.
!                 This changed value of control affects only
!                 the current occurrence of the current message.
!
  implicit none

  integer (KIND=ikind) kontrl
  integer (KIND=ikind) level
  CHARACTER ( len = * ) LIBRAR
  character ( len = * ) messg
  integer (KIND=ikind) nerr
  character ( len = *  ) SUBROU

  RETURN
END SUBROUTINE XERCNT

SUBROUTINE FDUMP ( )

!*****************************************************************************80
!
!! FDUMP can be used to print a symbolic dump.
!
!  Discussion:
!
!    FDUMP is intended to be replaced by a locally written
!    version which produces a symbolic dump.  Failing this,
!    it should be replaced by a version which prints the
!    subprogram nesting list.  Note that this dump must be
!    printed on each of up to five files, as indicated by the
!    XGETUA routine.  See XSETUA and XGETUA for details.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Ron Jones
!
!  Reference:
!
!    Ron Jones, David Kahaner,
!    XERROR, The SLATEC Error Handling Package,
!    Software: Practice and Experience,
!    Volume 13, Number 3, 1983, pages 251-257.
!
  implicit none

  RETURN
END SUBROUTINE FDUMP






!**************************************************** PRIVATE Level 4





SUBROUTINE XGETUA ( IUNITA, N )

!*****************************************************************************80
!
!! XGETUA returns error unit numbers.
!
!  Discussion:
!
!    XGETUA may be called to determine the unit number or numbers
!    to which error messages are being sent.
!    These unit numbers may have been set by a call to XSETUN,
!    or a call to XSETUA, or may be a default value.
!
!  Modified:
!
!    05 April 2015
!
!  Author:
!
!    Ron Jones
!
!  Reference:
!
!    Ron Jones, David Kahaner,
!    XERROR, The SLATEC Error Handling Package,
!    Software: Practice and Experience,
!    Volume 13, Number 3, 1983, pages 251-257.
!
!  Parameters:
!
!      --Output--
!        IUNIT - an array of one to five unit numbers, depending
!                on the value of N.  A value of zero refers to the
!                default unit, as defined by the I1MACH machine
!                constant routine.  Only IUNIT(1),...,IUNIT(N) are
!                defined by XGETUA.  The values of IUNIT(N+1),...,
!                IUNIT(5) are not defined (for N .LT. 5) or altered
!                in any way by XGETUA.
!
!        N     - the number of units to which copies of the
!                error messages are being sent.  N will be in the
!                range from 1 to 5.
!
  implicit none

  integer (KIND=ikind) i
  integer (KIND=ikind) index
  integer (KIND=ikind) iunita(5)
!  integer (KIND=ikind) j4save
  integer (KIND=ikind) n

  N = J4SAVE(5,0,.FALSE.)

  DO I=1,N
    INDEX = I+4
    IF (I == 1) then
      INDEX = 3
    end if
    IUNITA(I) = J4SAVE(INDEX,0,.FALSE.)
  end do

  RETURN
END SUBROUTINE XGETUA

function i1mach ( i )

!*****************************************************************************80
!
!! I1MACH returns integer machine constants.
!
!  Discussion:
!
!    Input/output unit numbers.
!
!      I1MACH(1) = the standard input unit.
!      I1MACH(2) = the standard output unit.
!      I1MACH(3) = the standard punch unit.
!      I1MACH(4) = the standard error message unit.
!
!    Words.
!
!      I1MACH(5) = the number of bits per integer storage unit.
!      I1MACH(6) = the number of characters per integer storage unit.
!
!    Integers.
!
!    Assume integer (KIND=ikind)s are represented in the S digit base A form:
!
!      Sign * (X(S-1)*A^(S-1) + ... + X(1)*A + X(0))
!
!    where 0 <= X(1:S-1) < A.
!
!      I1MACH(7) = A, the base.
!      I1MACH(8) = S, the number of base A digits.
!      I1MACH(9) = A^S-1, the largest integer.
!
!    Floating point numbers
!
!    Assume floating point numbers are represented in the T digit 
!    base B form:
!
!      Sign * (B^E) * ((X(1)/B) + ... + (X(T)/B^T) )
!
!    where 0 <= X(I) < B for I=1 to T, 0 < X(1) and EMIN <= E <= EMAX.
!
!      I1MACH(10) = B, the base.
!
!    Single precision
!
!      I1MACH(11) = T, the number of base B digits.
!      I1MACH(12) = EMIN, the smallest exponent E.
!      I1MACH(13) = EMAX, the largest exponent E.
!
!    real (KIND=rkind)
!
!      I1MACH(14) = T, the number of base B digits.
!      I1MACH(15) = EMIN, the smallest exponent E.
!      I1MACH(16) = EMAX, the largest exponent E.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license. 
!
!  Modified:
!
!    24 April 2007
!
!  Author:
!
!    Original FORTRAN77 version by Phyllis Fox, Andrew Hall, Norman Schryer.
!    FORTRAN90 version by John Burkardt.
!
!  Reference:
!
!    Phyllis Fox, Andrew Hall, Norman Schryer,
!    Algorithm 528,
!    Framework for a Portable Library,
!    ACM Transactions on Mathematical Software,
!    Volume 4, Number 2, June 1978, page 176-188.
!
!  Parameters:
!
!    Input, integer (KIND=ikind) I, chooses the parameter to be returned.
!    1 <= I <= 16.
!
!    Output, integer (KIND=ikind) I1MACH, the value of the chosen parameter.
!
  implicit none

  integer (KIND=ikind) i
  integer (KIND=ikind) i1mach

  if ( i < 1 ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'I1MACH - Fatal error!'
    write ( *, '(a)' ) '  The input argument I is out of bounds.'
    write ( *, '(a)' ) '  Legal values satisfy 1 <= I <= 16.'
    write ( *, '(a,i12)' ) '  I = ', i
    i1mach = 0
    stop
  else if ( i == 1 ) then
    i1mach = 5
  else if ( i == 2 ) then
    i1mach = 6
  else if ( i == 3 ) then
    i1mach = 7
  else if ( i == 4 ) then
    i1mach = 6
  else if ( i == 5 ) then
    i1mach = 32
  else if ( i == 6 ) then
    i1mach = 4
  else if ( i == 7 ) then
    i1mach = 2
  else if ( i == 8 ) then
    i1mach = 31
  else if ( i == 9 ) then
    i1mach = 2147483647
  else if ( i == 10 ) then
    i1mach = 2
  else if ( i == 11 ) then
    i1mach = 24
  else if ( i == 12 ) then
    i1mach = -125
  else if ( i == 13 ) then
    i1mach = 128
  else if ( i == 14 ) then
    i1mach = 53
  else if ( i == 15 ) then
    i1mach = -1021
  else if ( i == 16 ) then
    i1mach = 1024
  else if ( 16 < i ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'I1MACH - Fatal error!'
    write ( *, '(a)' ) '  The input argument I is out of bounds.'
    write ( *, '(a)' ) '  Legal values satisfy 1 <= I <= 16.'
    write ( *, '(a,i12)' ) '  I = ', i
    i1mach = 0
    stop
  end if

  return
end function i1mach

End Module pchip_mod
