Program test
!
  Use kind_parameters_mod
  Use timing_data_mod
  Use integration_data_mod
  Use integration_function_mod
!
  Implicit None
!
  Real(KIND=rkind),    Parameter              :: tolm1=-1.0_rkind, tol5=1.0e-5_rkind, tol6=1.0e-6_rkind, tol7=1.0e-7_rkind, tol8=1.0e-8_rkind, tol9=1.0e-9_rkind
  Real(KIND=rkind),    Parameter              :: tol10=1.0e-10_rkind, tol11=1.0e-11_rkind, tol12=1.0e-12_rkind, tol13=1.0e-13_rkind, tol14=1.0e-14_rkind
  Integer(KIND=ikind)                         :: i, N, LU, mymode
  Real(KIND=rkind)                            :: A, B, eB, tol, bmean=1.0e30_rkind, btol, etol, mean
  Real(KIND=rkind), Allocatable, Dimension(:) :: X, Y, Ym1
  Character(LEN=128)                          :: bmeth
  Type ( Integration_Data )                   :: ID
  Type ( Timing_Data )                        :: TD
!
  Procedure ( Integration_Function ), Pointer :: F1 => null()
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Open output file
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Open ( newunit=LU, file='timing.out', status='replace' )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Set timing parameters
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Call TD%set_Units ( TD%Seconds )
  Call TD%set_Mode ( TD%CPU_Time )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Setting values for integration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(/,a)' ) '**************************************************************'
  Write ( *, '(a)' ) 'Setting values:'
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Set initial parameters for integration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  A = 0.0_rkind
  B = 1.0_rkind
  eB = A
  N = 100002_ikind
  Write ( *, '(a,1pe14.7,1x,1pe14.7,1x,i10)' ) 'Set values: A/B/N = ', A, B, N
  F1 => Pi_Func
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Calculate X values to compare with same algorithm in constant delta integration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Allocate ( X(N) )
  Do i = 1, N
     X(i) = A + dble(i-1) * ( B - A ) / dble(N-1)
  End Do
  If ( absolute ( A, X(1), tol14 ) ) Error Stop "A not equal to X(1) to 1.0e-14 with N=100,002"
  If ( absolute ( B, X(N), tol14 ) ) Error Stop "B not equal to X(N) to 1.0e-14 with N=100,002"
  Write ( *, '(a,1pe14.7,1x,1pe14.7)' ) 'Set X values, X(1), X(N) = ', X(1), X(N)
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Calculate Ym1 values to compare with same algorithm in constant delta integration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Allocate ( Ym1(N-1) )
  Do i = 1, N-1
     Ym1(i) = F1 ( X(i) )
  End Do
  Write ( *, '(a,1pe14.7,1x,1pe14.7)' ) 'Set Ym1 values, Ym1(1), Ym1(N-1) = ', Ym1(1), Ym1(N-1)
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Calculate Y values to compare with same algorithm in constant delta integration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Allocate ( Y(N) )
  Do i = 1, N
     Y(i) = F1 ( X(i) )
  End Do
  If ( absolute ( F1(A), Y(1), tol14 ) ) Error Stop "pi_func(A) not equal to Y(1) to 1.0e-14 with N=100,002"
  If ( absolute ( F1(B), Y(N), tol14 ) ) Error Stop "pi_func(B) not equal to Y(N) to 1.0e-14 with N=100,002"
  Write ( *, '(a,3(1pe14.7,a),1pe14.7)' ) 'Set Y values, Y(1), Y(N) = ', Y(1), ' = ', F1(A), ' and ', Y(N), ' = ', F1(B)
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Checking that error checks are working
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(/,a)' ) '**************************************************************'
  Write ( *, '(a)' ) 'Checking Errors:'
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Check X and Y are not the same size error
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  mymode = ID%Rect_Left
  tol    = tolm1
  N      = 100002_ikind
  Write ( *, '(a)', advance='no' ) 'Testing for X and Ym1 are not the same size Error: '
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Ym1 )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Check N = 1
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  mymode = ID%Rect_Right
  tol    = tolm1
  N      = 1_ikind
  Write ( *, '(a)', advance='no' ) 'Testing for N=1 Error: '
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Check A=B
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  mymode = ID%Trap
  tol    = tolm1
  N      = 100002_ikind
  Write ( *, '(a)', advance='no' ) 'Testing for A=B Error: '
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=eB )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Check Method incorrect
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  mymode = 0
  tol    = tolm1
  N      = 100002_ikind
  Write ( *, '(a)', advance='no' ) 'Tested for incorrect method: '
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Write to user
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(/,a  )' ) '**************************************************************'
  Write ( *, '(  a  )' ) 'Starting Integration Methods with 1000 iterations for timing'
  Write ( *, '(  a,/)' ) '**************************************************************'
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Rectangle Left
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting Rectangular Left'
  mymode = ID%Rect_Left
  tol    = tol5
  N      = 100002_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))', advance='no' ) 'Using Function,   mean = ', mean, '   tol = ', etol
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Table Data, mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Rectangle Right
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting Rectangular Right'
  mymode = ID%Rect_Right
  tol    = tol5
  N      = 100002_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))', advance='no' ) 'Using Function,   mean = ', mean, '   tol = ', etol
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Table Data, mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Trapezoidal
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting Trapezoidal'
  mymode = ID%Trap
  tol    = tol11
  N      = 100002_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))', advance='no' ) 'Using Function,   mean = ', mean, '   tol = ', etol
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Table Data, mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Cubic Hermit
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting Cubic Hermit'
  mymode = ID%Hermit
  tol    = tol13
  N      = 100002_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))', advance='no' ) 'Using Function,   mean = ', mean, '   tol = ', etol
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Table Data, mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! 1/3 Simpson's Rule
!   N needs to be a multiple of 2
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting 1/3 Simpsons Rule'
  mymode = ID%Simpson1
  tol    = tol5
  N      = 100002_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))', advance='no' ) 'Using Function,   mean = ', mean, '   tol = ', etol
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Table Data, mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! 3/8 Simpson's Rule
!   N needs to be a multiple of 3
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting 3/8 Simpsons Rule'
  mymode = ID%Simpson2
  tol    = tol6
  N      = 100002_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))', advance='no' ) 'Using Function,   mean = ', mean, '   tol = ', etol
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Table Data, mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Piece-wise Gaussian
!   N = 2
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting Piecewise Gaussian with N=2'
  mymode = ID%PW_Gauss
  tol    = tol13
  N      = 2_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Function,   mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Gaussian
!   N = 8 (matches ther tol for PW_Gauss above)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting Gaussian with N=10'
  mymode = ID%Gauss
  tol    = tol13
  N      = 10_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Function,   mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Piece-wise Gaussian
!   N = 31
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting Piecewise Gaussian with N=31'
  mymode = ID%PW_Gauss
  tol    = tol13
  N      = 31_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Function,   mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Gaussian
!   N = 31 (matches ther tol for PW_Gauss above)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(a,t40)', advance='no' ) 'Starting Gaussian with N=31'
  mymode = ID%Gauss
  tol    = tol13
  N      = 31_ikind
  Call IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( *, '(3x,2(a,1pe10.3))'               ) 'Using Function,   mean = ', mean, '   tol = ', etol
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Close file
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( unit=LU, fmt='(20("*")," WINNER")' )
  Write ( unit=LU, fmt=1 ) trim(bmeth), bmean, btol
  Write ( unit=LU, fmt='(20("*")," WINNER")' )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Close file
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Close ( unit=LU )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! All passed!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( *, '(/,a)' ) '**************************************************************'
  Write ( *, '(  a)' ) 'Test passed.'
  Write ( *, '(  a)' ) '**************************************************************'
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Format Statements
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
1 Format ( a, 2x, 'Mean Time = ', 1pe14.7, ' secs  tolerance = ', 1pe14.7 )
!
Contains
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Subroutine IF_Test ( mymode, tol, mean, etol, bmean, btol, bmeth, N, A, B, X, Y )
!
    Use kind_parameters_mod
    Use timing_data_mod
    Use integration_data_mod
    Use integration_function_mod
!
    Implicit None
!
    Integer(KIND=ikind), Parameter                                        :: iter=1000
    Real(KIND=rkind),    Parameter                                        :: pi = 4.0_rkind * atan ( 1.0_rkind )
!
    Integer(KIND=ikind),                                      Intent(in)  :: mymode
    Real(KIND=rkind),                                         Intent(in)  :: tol
    Real(KIND=rkind),                                         Intent(out) :: bmean, btol, etol, mean
    Character(LEN=*),                                         Intent(out) :: bmeth
!
    Integer(KIND=ikind), Optional,                            Intent(in)  :: N
    Real(KIND=rkind),    Optional,                            Intent(in)  :: A, B
!
    Real(KIND=rkind),    Optional, Allocatable, Dimension(:), Intent(in)  :: X, Y
!
    Integer(KIND=ikind)                                                   :: i
    Real(KIND=rkind)                                                      :: apx_pi
    Character(LEN=64)                                                     :: ctol, cN, CNtol
    Logical                                                               :: F
!
    Procedure ( Integration_Function ), Pointer                           :: F1=>null()
!
    F1 => Pi_Func
!
    Call ID%set_Method ( mymode )
    If ( Present(X)  .and. Present(Y) ) Then
       F = .false.
    Else If ( Present(N) ) Then
       Call ID%set_ABN ( A, B, N )
       F = .true.
    End If
    Call TD%set_N ( 2 )
!
    Call TD%Time ( )
    Do i = 1, iter
       If ( F ) Then
          apx_pi = ID%Integrate ( F1 )
          If ( apx_pi .lt. 0.0_rkind ) Exit
       Else
          apx_pi = ID%Integrate ( X, Y )
          If ( apx_pi .lt. 0.0_rkind ) Exit
       End If
    End Do
    Call TD%Time ( )
!
    If ( F ) Then
       Write ( cN, '(i6.6)' ) N
    Else
       Write ( cN, '(i6.6)' ) Size(X)
    End If
    Write ( ctol, '(1pe8.1)' ) tol
    If ( F ) Then
       cNtol = 'Function with N=' // trim(cN) // ' tol=' // trim(ctol)
    Else
       cNtol = 'XY_Data  with N=' // trim(cN) // ' tol=' // trim(ctol)
    End If
!
    If ( tol .lt. 0.0_rkind ) Then
       If ( absolute ( apx_pi, tol, 1.0e-10_rkind ) ) Then
          Write(*,1) ID%CMethods(mymode), trim(cNtol)
          Error Stop "Test Failed."
       End If
    Else
       If ( absolute ( apx_pi, pi, tol ) ) Then
          Write(*,1) ID%CMethods(mymode), trim(cNtol)
          Error Stop "Test Failed."
       End If
    End If
!
    mean = TD%Delta_Time(2,1) / real(iter)
    etol = abs(pi-apx_pi)/pi
!
    If ( tol .gt. 0.0_rkind ) Write ( unit=LU, fmt=1 ) ID%CMethods(mymode), trim(cNtol), mean, etol
!
    If ( bmean .gt. mean  .and.  tol .gt. 0.0_rkind ) Then
       bmean = mean
       btol  = etol
       bmeth = ID%CMethods(mymode) // ' ' // cNtol
    End If
!
1   Format ( a, 1x, a, :, 2x, 'Mean Time = ', 1pe14.7, ' secs  tolerance = ', 1pe14.7 )
!
  End Subroutine IF_Test
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  elemental function absolute ( val, expect, tol ) result ( failed )
    implicit none
    real(KIND=rkind), Intent(in) :: val, expect, tol
    logical                      :: failed
    real(KIND=rkind)             :: re
    if ( expect .ne. 0.0_rkind ) Then
       re = abs(val-expect)/abs(expect)
    else
       re = abs(val-expect)
    end if
    if ( re .le. tol ) then
       failed = .false.
    else
       failed = .true.
    end If
!
 end function absolute
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
End Program test
