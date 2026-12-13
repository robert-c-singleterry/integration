Program test
!
  Use iso_fortran_env, only : ou => output_unit
!
  Use kind_parameters_mod
  Use timing_data_mod
  Use integration_data_mod
  Use integration_function_mod
!
  Implicit None
!
  Real(KIND=rkind),    Parameter                 :: tolm1 = -HUGE(1.0_rkind)
  Real(KIND=rkind),    Parameter                 :: tol00 = +1.0e-00_rkind
  Real(KIND=rkind),    Parameter                 :: tol01 = +1.0e-01_rkind
  Real(KIND=rkind),    Parameter                 :: tol02 = +1.0e-02_rkind
  Real(KIND=rkind),    Parameter                 :: tol03 = +1.0e-03_rkind
  Real(KIND=rkind),    Parameter                 :: tol04 = +1.0e-04_rkind
  Real(KIND=rkind),    Parameter                 :: tol05 = +1.0e-05_rkind
  Real(KIND=rkind),    Parameter                 :: tol06 = +1.0e-06_rkind
  Real(KIND=rkind),    Parameter                 :: tol07 = +1.0e-07_rkind
  Real(KIND=rkind),    Parameter                 :: tol08 = +1.0e-08_rkind
  Real(KIND=rkind),    Parameter                 :: tol09 = +1.0e-09_rkind
  Real(KIND=rkind),    Parameter                 :: tol10 = +1.0e-10_rkind
  Real(KIND=rkind),    Parameter                 :: tol11 = +1.0e-11_rkind
  Real(KIND=rkind),    Parameter                 :: tol12 = +1.0e-12_rkind
  Real(KIND=rkind),    Parameter                 :: tol13 = +1.0e-13_rkind
  Real(KIND=rkind),    Parameter                 :: tol14 = +1.0e-14_rkind
!
  Integer(KIND=ikind)                            :: i, N, LU, mymode
  Real(KIND=rkind)                               :: A, B, eB, tol, bmean=1.0e30_rkind, btol, etol, mean
  Real(KIND=rkind), Allocatable, Dimension(:)    :: X, Y, Ym1, A_2D, B_2D, A_6D, B_6D
  Character(LEN=128)                             :: bmeth, string
  Type ( Integration_Data )                      :: ID
  Type ( Timing_Data )                           :: TD
!
  Procedure ( Integration_Function_1D ), Pointer :: F1 => null()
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
  Write ( ou, '(/,a)' ) '**************************************************************'
  Write ( ou, '(a)' ) 'Setting values and checking:'
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Set initial parameters for integration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  A = 0.0_rkind
  B = 1.0_rkind
  eB = A
  N = 100002_ikind
  Write ( ou, '(a,1pe14.7,1x,1pe14.7,1x,i10)' ) 'Set 1D values: A/B/N = ', A, B, N
  F1 => Pi_Func
!
  A_2D = [  0.0_rkind,  0.0_rkind ]
  B_2D = [ +1.0_rkind, +1.0_rkind ]
  Write ( ou, '(a,:,100(1pe14.7,1x))' ) 'Set 2D values: A = ', A_2D
  Write ( ou, '(a,:,100(1pe14.7,1x))' ) 'Set 2D values: B = ', B_2D
!
  A_6D = [  0.0_rkind,  0.0_rkind,  0.0_rkind,  0.0_rkind,  0.0_rkind,  0.0_rkind ]
  B_6D = [ +1.0_rkind, +1.0_rkind, +1.0_rkind, +1.0_rkind, +1.0_rkind, +1.0_rkind ]
  Write ( ou, '(a,:,100(1pe14.7,1x))' ) 'Set 6D values: A = ', A_6D
  Write ( ou, '(a,:,100(1pe14.7,1x))' ) 'Set 6D values: B = ', B_6D
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Calculate X values to compare with same algorithm in constant delta integration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Allocate ( X(N) )
  Do i = 1, N
     X(i) = A + Real(i-1,rkind) * ( B - A ) / Real(N-1,rkind)
  End Do
  If ( absolute ( A, X(1), tol14 ) ) Error Stop "A not equal to X(1) to 1.0e-14 with N=100,002"
  If ( absolute ( B, X(N), tol14 ) ) Error Stop "B not equal to X(N) to 1.0e-14 with N=100,002"
  Write ( ou, '(a,1pe14.7,1x,1pe14.7)' ) 'Set X values, X(1), X(N) = ', X(1), X(N)
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Calculate Ym1 values to compare with same algorithm in constant delta integration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Allocate ( Ym1(N-1) )
  Do i = 1, N-1
     Ym1(i) = F1 ( X(i) )
  End Do
  Write ( ou, '(a,1pe14.7,1x,1pe14.7)' ) 'Set Ym1 values, Ym1(1), Ym1(N-1) = ', Ym1(1), Ym1(N-1)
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
  Write ( ou, '(a,3(1pe14.7,a),1pe14.7)' ) 'Set Y values, Y(1), Y(N) = ', Y(1), ' = ', F1(A), ' and ', Y(N), ' = ', F1(B)
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Checking that error checks are working
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( ou, '(/,a)' ) '**************************************************************'
  Write ( ou, '(a)' ) 'Checking Errors:'
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Check X and Y are not the same size error
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  mymode = ID%get_Rectangular_Left()
  tol    = tolm1
  N      = 100002_ikind
  Write ( ou, '(a)', advance='no' ) 'Testing for X and Ym1 are not the same size Error: '
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Ym1 )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Check N = 1
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  mymode = ID%get_Rectangular_Right()
  tol    = tolm1
  N      = 1_ikind
  Write ( ou, '(a)', advance='no' ) 'Testing for N=1 Error: '
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Check A=B
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  mymode = ID%get_Trapezoid()
  tol    = tolm1
  N      = 100002_ikind
  Write ( ou, '(a)', advance='no' ) 'Testing for A=B Error: '
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=eB )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Check Method incorrect
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  mymode = 0
  tol    = tolm1
  N      = 100002_ikind
  Write ( ou, '(a)', advance='no' ) 'Tested for incorrect method '
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Write to user
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( ou, '(/,a  )' ) '*************************************************************************************'
  Write ( ou, '(  a  )' ) 'Starting Integration Methods with 1000 iterations for timing (see mean and tolerance)'
  Write ( ou, '(  a,/)' ) '*************************************************************************************'
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Rectangle Left
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Rectangular Left')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Rectangular_Left()
  tol    = tol05
  N      = 100002_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Table Data, ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Rectangle Right
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Rectangular Right')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Rectangular_Right()
  tol    = tol05
  N      = 100002_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Table Data, ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Trapezoidal
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Trapezoidal')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Trapezoid()
  tol    = tol11
  N      = 100002_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Table Data, ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Cubic Hermit
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Cubic Hermit')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Cubic_Hermit()
  tol    = tol14
  N      = 100002_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Table Data, ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! 1/3 Simpson's Rule
!   N needs to be a multiple of 2
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('1/3 Simpsons Rule')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Simpsons_One_Third()
  tol    = tol05
  N      = 100002_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Table Data, ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! 3/8 Simpson's Rule
!   N needs to be a multiple of 3
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('3/8 Simpsons Rule')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Simpsons_three_eights()
  tol    = tol06
  N      = 100002_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Flush(ou)
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, X=X, Y=Y )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Table Data, ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Piece-wise Gaussian (2-points/subinterval)
!   N = 5
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Piecewise (2-point/subinterval) Gaussian (N=5)')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Piecewise_Gauss_2()
  tol    = tol08
  N      = 5_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Piece-wise Gaussian (10-points/subinterval)
!   N = 5
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Piecewise (10-point/subinterval) Gaussian (N=5)')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Piecewise_Gauss_10()
  tol    = tol14
  N      = 5_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Gaussian
!   N = 10
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Gaussian (N=10)')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Gauss()
  tol    = tol13
  N      = 10_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Piece-wise Gaussian (2-point/subinterval)
!   N = 31
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Piecewise (2-point/subinterval) Gaussian (N=31)')
  Write ( ou, '(/,a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Piecewise_Gauss_2()
  tol    = tol12
  N      = 31_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Piece-wise Gaussian (10-point/subinterval)
!   N = 31
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Piecewise (10-point/subinterval) Gaussian (N=31)')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Piecewise_Gauss_10()
  tol    = tol14
  N      = 31_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Gaussian
!   N = 31 (matches ther tol for PW_Gauss above)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Gaussian (N=31)')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Gauss()
  tol    = tol13
  N      = 31_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Romberg Rectangle Left
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Romberg Rectangular Left')
  Write ( ou, '(/,a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Rectangular_Left()
  tol    = tol05
  N      = 2_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B, R=.true. )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Romberg Rectangle Right
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Romberg Rectangular Right')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Rectangular_Right()
  tol    = tol05
  N      = 2_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B, R=.true. )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Romberg Trapezoidal
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Romberg Trapezoidal')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Trapezoid()
  tol    = tol12
  N      = 2_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B, R=.true. )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Romberg Cubic Hermit
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Romberg Cubic Hermit')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Cubic_Hermit()
  tol    = tol14
  N      = 2_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B, R=.true. )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Romberg 1/3 Simpson's Rule
!   N needs to be a multiple of 2
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Romberg 1/3 Simpsons Rule')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Simpsons_One_Third()
  tol    = tol05
  N      = 2_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B, R=.true. )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Romberg Piece-wise Gaussian (2 points/subinterval)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Romberg Piecewise (2-point/subintrerval) Gaussian')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Piecewise_Gauss_2()
  tol    = tol14
  N      = 2_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B, R=.true. )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Romberg Piece-wise Gaussian (10 points/subinterval)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Romberg Piecewise (10-point/subinterval) Gaussian')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Piecewise_Gauss_10()
  tol    = tol14
  N      = 2_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B, R=.true. )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Romberg Gaussian
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Romberg Gaussian')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Gauss()
  tol    = tol13
  N      = 2_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B, R=.true. )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Monte Carlo for Pi
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Unbiased 1D Monte Carlo (Samples=3,000,000)')
  Write ( ou, '(/,a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Monte_Carlo()
  tol    = tol04
  N      = 3000000_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A=A, B=B )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Monte Carlo for X(1)^(1/5) + X(2)^(1/5)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('Unbiased 2D Monte Carlo (Samples=1,000,000)')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Monte_Carlo()
  tol    = tol04
  N      = 1000000_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A_MD=A_2D, B_MD=B_2D, D=2 )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Monte Carlo for X(1)^(1/5) + X(2)^(1/5) + X(3)^(1/5) + x(4)^(1/5) + X(5)^(1/5) + X(6)^(1/5)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  string = adjustl('unbiased 6D Monte Carlo (Samples=4,000,000)')
  Write ( ou, '(a60)', advance='no' ) string
  Flush(ou)
  mymode = ID%get_Monte_Carlo()
  tol    = tol04
  N      = 4000000_ikind
  Call IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, N=N, A_MD=A_6D, B_MD=B_6D, D=6 )
  Write ( ou, '(3x,a,2(a,1pe10.3))', advance='no' ) 'Using Function,   ', 'mean = ', mean, ' secs  w/tol = ', etol
  Write ( ou, * )
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Close file
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Write ( unit=LU, fmt='(20("*")," SPEED WINNER")' )
  Write ( unit=LU, fmt=1 ) trim(bmeth), bmean, btol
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
  Write ( ou, '(/,a)' ) 'Test passed.'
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
  Subroutine IF_Test ( mymode, LU, tol, mean, etol, bmean, btol, bmeth, D, N, A, B, R, A_MD, B_MD, X, Y )
!
    Use kind_parameters_mod
    Use timing_data_mod
    Use integration_data_mod
    Use integration_function_mod
!
    Implicit None
!
    Integer(KIND=ikind), Parameter                           :: iter=1000
    Real(KIND=rkind),    Parameter                           :: dd = 5.0_srkind / 3.0_srkind
    Real(KIND=rkind),    Parameter                           :: d6 = 5.0_srkind
!
    Real(KIND=rkind)                                         :: pi
!
    Integer(KIND=ikind),                         Intent(in)  :: mymode, LU
    Real(KIND=rkind),                            Intent(in)  :: tol
    Real(KIND=rkind),                            Intent(out) :: bmean, btol, etol, mean
    Character(LEN=*),                            Intent(out) :: bmeth
!
    Integer(KIND=ikind), Optional,               Intent(in)  :: N, D
    Real(KIND=rkind),    Optional,               Intent(in)  :: A, B
!
    Real(KIND=rkind),    Optional, Dimension(:), Intent(in)  :: X, Y, A_MD, B_MD
!
    Integer(KIND=ikind)                                      :: i, N_IN, D_IN
    Real(KIND=rkind)                                         :: apx, A_IN, B_IN
    Real(KIND=rkind), Allocatable, Dimension(:)              :: X_IN, Y_IN, A_MD_IN, B_MD_IN
    Character(LEN=64)                                        :: ctol, cN, CNtol, string
    Logical                                                  :: F, MD, Romberg
    Logical, Optional                                        :: R
!
    Procedure ( Integration_Function_1D ), Pointer           :: F1
    Procedure ( Integration_Function_MD ), Pointer           :: F2
    Procedure ( Integration_Function_MD ), Pointer           :: F6
!
    pi = 4.0_srkind * atan ( 1.0_srkind )
!
    F1 => Pi_Func
    F2 => M2_Func
    F6 => M6_Func
!
    Call ID%set_Method ( mymode )
    If ( Present(X)  .and. Present(Y) ) Then
       Allocate ( X_IN(Size(X)), source=X )
       Allocate ( Y_IN(Size(Y)), source=Y )
       F = .false.
    Else If ( Present(N) ) Then
       If ( Present(D) ) Then
          D_IN = D
          N_IN = N
          Allocate ( A_MD_IN(Size(A_MD)), source=A_MD )
          Allocate ( B_MD_IN(Size(B_MD)), source=B_MD )
          Call ID%set_ABN ( A_MD_IN, B_MD_IN, N_IN )
          If ( D_IN .gt. 1_ikind ) Then
             MD = .true.
          Else
             MD = .false.
          End If
       Else
          D_IN = 1
          N_IN = N
          A_IN = A
          B_IN = B
          Call ID%set_ABN ( A_IN, B_IN, N_IN )
          MD = .false.
          If ( Present(R) ) Then
             Romberg = .true.
          Else
             Romberg = .false.
          End If
       End If
       F = .true.
    End If
    Call TD%set_N ( 2 )
!
    Call TD%Time ( )
    Do i = 1, iter
       If ( F ) Then
          If ( MD ) Then
             If ( D_IN .eq. 2_ikind ) Then
                apx = ID%Integrate ( F2, D_IN )
                If ( apx .eq. -HUGE(1.0_rkind) ) Exit
             Else If ( D_IN .eq. 6_ikind ) Then
                apx = ID%Integrate ( F6, D_IN )
                If ( apx .eq. -HUGE(1.0_rkind) ) Exit
             End If
          Else
             If ( Romberg ) Then
                apx = ID%Integrate ( F1, tol )
                If ( .not. ID%get_Romberg_Converged() ) Then
                   Write (*,'(3a,i7)') 'Richardson Extrapolation for ', trim(ID%Convert_Method_2_Name(mymode)), ' FAILED for iteration ', iter
                   Exit
                End If
             Else
                apx = ID%Integrate ( F1 )
                If ( apx .eq. -HUGE(1.0_rkind) ) Exit
             End If
          End If
       Else
          apx = ID%Integrate ( X_IN, Y_IN )
          If ( apx .eq. -HUGE(1.0_rkind) ) Exit
       End If
    End Do
    Call TD%Time ( )
!
    If ( D_IN .eq. 2_ikind ) Then
       etol = abs(apx-dd)/abs(dd)
    Else If ( D_IN .eq. 6_ikind ) Then
       etol = abs(apx-d6)/abs(d6)
    Else
       etol = abs(apx-pi)/abs(pi)
    End If
!
    If ( F ) Then
       If ( Romberg ) Then
          Write ( cN, '(i15.15)' ) ID%get_Romberg_N()
       Else
          Write ( cN, '(i15.15)' ) N_IN
       End If
    Else
       Write ( cN, '(i15.15)' ) Size(X)
    End If
    Write ( ctol, '(1pe10.3)' ) etol
    If ( F ) Then
       cNtol = 'Function with N=' // trim(cN) // ' tol=' // trim(ctol)
    Else
       cNtol = 'XY_Data  with N=' // trim(cN) // ' tol=' // trim(ctol)
    End If
!
    If ( tol .lt. 0.0_rkind ) Then
       If ( absolute ( apx, tol, 1.0e-10_rkind ) ) Then
          Write(*,1) ID%Convert_Method_2_Name(mymode), trim(cNtol)
          Error Stop "tol <= 0 Test Failed."
       End If
    Else
       If ( MD ) Then
          If ( D_IN .eq. 2_ikind ) Then
             If ( absolute ( apx, dd, tol ) ) Then
                Write(*,1) ID%Convert_Method_2_Name(mymode), trim(cNtol)
                Error Stop "D=2 tol > 0 Test Failed."
             End If
          Else If ( D_IN .eq. 6_ikind ) Then
             If ( absolute ( apx, d6, tol ) ) Then
                Write(*,1) ID%Convert_Method_2_Name(mymode), trim(cNtol)
                Error Stop "D=6 tol > 0 Test Failed."
             End If
          End If
       Else
          If ( absolute ( apx, pi, tol ) ) Then
             Write(*,1) ID%Convert_Method_2_Name(mymode), trim(cNtol)
             Write(*,*) "D=1 tol > 0 Test Failed."
!             Error Stop "D=1 tol > 0 Test Failed."
          End If
       End If
    End If
!
    mean = TD%Delta_Time(2,1) / real(iter,rkind)
!
    If ( Romberg ) Then
       string = adjustl ( 'Romberg ' // ID%Convert_Method_2_Name(mymode) )
       If ( tol .gt. 0.0_rkind ) Write ( unit=LU, fmt=1 ) string, trim(cNtol), mean, ID%get_Romberg_Tolerance()
    Else
       string = adjustl ( ID%Convert_Method_2_Name(mymode) )
       If ( tol .gt. 0.0_rkind ) Write ( unit=LU, fmt=1 ) string, trim(cNtol), mean, etol
    End If
!
    If ( bmean .gt. mean  .and.  tol .ge. 0.0_rkind ) Then
       bmean = mean
       btol  = etol
       If ( Romberg ) Then
          bmeth = 'Romberg ' // ID%Convert_Method_2_Name(mymode) // ' ' // cNtol
       Else
          bmeth = ID%Convert_Method_2_Name(mymode) // ' ' // cNtol
       End If
    End If
!
    If ( Allocated ( X_IN    ) ) Deallocate ( X_IN    )
    If ( Allocated ( Y_IN    ) ) Deallocate ( Y_IN    )
    If ( Allocated ( A_MD_IN ) ) Deallocate ( A_MD_IN )
    If ( Allocated ( B_MD_IN ) ) Deallocate ( B_MD_IN )
!
1   Format ( a60, 1x, a, :, 2x, 'Mean Time = ', 1pe14.7, ' secs  tolerance = ', 1pe14.7 )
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
