Module integration_data_mod
!
  Use kind_parameters_mod
  Use random_number_data_mod
!
  Implicit None
!
  Private
  Public :: Integration_Data, Integration_Function_1D, Integration_Function_MD
!
!****************************************************************************************************
! NOTE: Method_F_First thru Method_F_Last MUST MUST MUST be quadrature methods
!
! TBD: at each fixed quadrature method extrapolation, ALL functions are re-evaluated.  Change to only
!      evaluate the new quadrature points
!****************************************************************************************************
!
  Type Integration_Data
!
     Private
!
     Integer(KIND=ikind)                             :: Rect_Left=1, Rect_Right=2, Trap=3, Hermit=4, Simpson1=5, Simpson2=6, PW2_Gauss=7, PW10_Gauss=8, Gauss=9, Monte_Carlo=10
     Integer(KIND=ikind)                             :: Method_First=1,                                                                                          Method_Last=10
     Integer(KIND=ikind)                             :: Method_F_First=1,                                                                       Method_F_Last=9
     Integer(KIND=ikind)                             :: Method_XY_First=1,                                 Method_XY_Last=6
!
     Character(LEN=32),              Dimension(1:10) :: CMethods = [ 'Rectangular (left bin boundary) ', &
                                                                     'Rectangular (right bin boundary)', &
                                                                     'Trapezoid                       ', &
                                                                     'Cubic Hermit                    ', &
                                                                     'Simpsons 1/3 Rule               ', &
                                                                     'Simpsons 3/8 Rule               ', &
                                                                     '2-Point/subinterval Gauss       ', &
                                                                     '10-Point/subinterval Gauss      ', &
                                                                     'Gauss                           ', &
                                                                     'Monte Carlo                     '  &
                                                                   ]
!
     Integer(KIND=ikind)                             :: N, Method, Dimen
     Real(KIND=rkind)                                :: A, B, Std_Err, Romberg_Tolerance
     Real(KIND=rkind),  Allocatable, Dimension(:)    :: X, Y, A_MD, B_MD
     Real(KIND=srkind), Allocatable, Dimension(:)    :: XG, WG
!
     Logical                                         :: Error, ABN_Set, Method_Set, Romberg_Converged
!
     Type ( Random_Number_Data )                     :: RND
!
  Contains
!
     Procedure, Private ::              Func_Integrate_1D, Func_Integrate_MD, XY_Integrate, Romberg
     Generic,   Public  :: Integrate => Func_Integrate_1D, Func_Integrate_MD, XY_Integrate, Romberg
!
     Procedure, Private ::               set_ABN_1D, set_ABN_MD
     Generic,   Public  :: set_ABN    => set_ABN_1D, set_ABN_MD
     Procedure, Public  :: set_Method
!
     Procedure, Public  :: get_Error
     Procedure, Public  :: get_First_Method,          get_Last_Method
     Procedure, Public  :: get_First_Table_Method,    get_Last_Table_Method
     Procedure, Public  :: get_First_Function_Method, get_Last_Function_Method
!
     Procedure, Public  :: get_Rectangular_Left
     Procedure, Public  :: get_Rectangular_Right
     Procedure, Public  :: get_Trapezoid
     Procedure, Public  :: get_Cubic_Hermit
     Procedure, Public  :: get_Simpsons_one_third
     Procedure, Public  :: get_Simpsons_three_eights
     Procedure, Public  :: get_Piecewise_Gauss_2
     Procedure, Public  :: get_Piecewise_Gauss_10
     Procedure, Public  :: get_Gauss
     Procedure, Public  :: get_Monte_Carlo
!
     Procedure, Public  :: get_Romberg_Converged
     Procedure, Public  :: get_Romberg_Tolerance
     Procedure, Public  :: get_Romberg_N
!
     Procedure, Public  :: Convert_Method_2_Name
!
     Procedure, Private :: gauleg, RL, RR, TP, HT, S1, S2, PWG2, PWG10, GA, MC_1D, MC_MD
!
  End Type Integration_Data
!
!****************************************************************************************************
!
  Abstract Interface
     Pure Function Integration_Function_1D ( X ) Result ( ans )
       Use kind_parameters_mod
       Implicit None
       Real(KIND=rkind), Intent(in) :: X
       Real(KIND=rkind)             :: ans
     End Function Integration_Function_1D
!
     Pure Function Integration_Function_MD ( X, D ) Result ( ans )
       Use kind_parameters_mod
       Implicit None
       Integer(KIND=ikind),            Intent(in) :: D
       Real(KIND=rkind), Dimension(D), Intent(in) :: X
       Real(KIND=rkind)                           :: ans
     End Function Integration_Function_MD
  End Interface
!
!****************************************************************************************************
!
  Interface
!
!****************************************************************************************************
!
     Module Subroutine set_ABN_1D ( ID, A, B, N )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Real(KIND=rkind),           Intent(in)    :: A, B
       Integer(KIND=ikind),        Intent(in)    :: N
     End Subroutine set_ABN_1D
!
     Module Subroutine set_ABN_MD ( ID, A, B, Samples )
       Implicit None
       Class ( Integration_Data ),     Intent(inout) :: ID
       Real(KIND=rkind), Dimension(:), Intent(in)    :: A, B
       Integer(KIND=ikind),            Intent(in)    :: Samples
     End Subroutine set_ABN_MD
!
     Module Subroutine set_Method ( ID, Method )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Integer(KIND=ikind),        Intent(in)    :: Method
     End Subroutine set_Method
!
!****************************************************************************************************
!
     Module Function Func_Integrate_1D ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),      Intent(inout) :: ID
       Procedure ( Integration_Function_1D ), Pointer :: Func
       Real(KIND=rkind)                               :: ans
     End Function Func_Integrate_1D
!
     Module Function Func_Integrate_MD ( ID, Func, D ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),      Intent(inout) :: ID
       Procedure ( Integration_Function_MD ), Pointer :: Func
       Integer(KIND=ikind),             Intent(in)    :: D
       Real(KIND=rkind)                               :: ans
     End Function Func_Integrate_MD
!
     Module Function XY_Integrate ( ID, X, Y ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),                  Intent(inout) :: ID
       Real(KIND=rkind), Allocatable, Dimension(:), Intent(in)    :: X, Y
       Real(KIND=rkind)                                           :: ans
     End Function XY_Integrate
!
     Module Function Romberg ( ID, Func, tol ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),      Intent(inout) :: ID
       Procedure ( Integration_Function_1D ), Pointer :: Func
       Real(KIND=rkind),                Intent(in)    :: tol
       Real(KIND=rkind)                               :: ans
     End Function Romberg
!
!****************************************************************************************************
!
     Module Pure Function get_First_Method ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_First_Method
!
     Module Pure Function get_Last_Method ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Last_Method
!
     Module Pure Function get_First_Table_Method ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_First_Table_Method
!
     Module Pure Function get_Last_Table_Method ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Last_Table_Method
!
     Module Pure Function get_First_Function_Method ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_First_Function_Method
!
     Module Pure Function get_Last_Function_Method ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Last_Function_Method
!
     Module Pure Function get_Error ( ID ) Result ( error )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Logical                                :: error
     End Function get_Error
!
!****************************************************************************************************
!
     Module Pure Function get_Rectangular_Left ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Rectangular_Left
!
     Module Pure Function get_Rectangular_Right ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Rectangular_Right
!
     Module Pure Function get_Trapezoid ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Trapezoid
!
     Module Pure Function get_Cubic_Hermit ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Cubic_Hermit
!
     Module Pure Function get_Simpsons_One_Third ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Simpsons_One_Third
!
     Module Pure Function get_Simpsons_Three_Eights ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Simpsons_Three_Eights
!
     Module Pure Function get_Piecewise_Gauss_2 ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Piecewise_Gauss_2
!
     Module Pure Function get_Piecewise_Gauss_10 ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Piecewise_Gauss_10
!
     Module Pure Function get_Gauss ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Gauss
!
     Module Pure Function get_Monte_Carlo ( ID ) Result ( method )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: method
     End Function get_Monte_Carlo
!
!****************************************************************************************************
!
     Module Pure Function get_Romberg_Converged ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Logical                                :: ans
     End Function get_Romberg_Converged
!
     Module Pure Function get_Romberg_Tolerance ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Real(KIND=rkind)                       :: ans
     End Function get_Romberg_Tolerance
!
     Module Pure Function get_Romberg_N ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind)                    :: ans
     End Function get_Romberg_N
!
!****************************************************************************************************
!
     Module Subroutine gauleg ( ID )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
     End Subroutine gauleg
!
     Module Pure Function Convert_Method_2_Name ( ID, method ) Result ( cmethod )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Integer(KIND=ikind),        Intent(in) :: method
       Character(LEN=32)                      :: cmethod
     End Function Convert_Method_2_Name
!
!****************************************************************************************************
!
     Module Pure Function RL ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Real(KIND=rkind)                       :: ans
     End Function RL
!
     Module Pure Function RR ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Real(KIND=rkind)                       :: ans
     End Function RR
!
     Module Pure Function TP ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Real(KIND=rkind)                       :: ans
     End Function TP
!
     Module Pure Function HT ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Real(KIND=rkind)                       :: ans
     End Function HT
!
     Module Pure Function S1 ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Real(KIND=rkind)                       :: ans
     End Function S1
!
     Module Pure Function S2 ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(in) :: ID
       Real(KIND=rkind)                       :: ans
     End Function S2
!
     Module Pure Function PWG2 ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),         Intent(in) :: ID
       Procedure ( Integration_Function_1D ), Pointer :: Func
       Real(KIND=rkind)                               :: ans
     End Function PWG2
!
     Module Pure Function PWG10 ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),         Intent(in) :: ID
       Procedure ( Integration_Function_1D ), Pointer :: Func
       Real(KIND=rkind)                               :: ans
     End Function PWG10
!
     Module Pure Function GA ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),          Intent(in) :: ID
       Procedure ( Integration_Function_1D ), Pointer :: Func
       Real(KIND=rkind)                               :: ans
     End Function GA
!
     Module Pure Function MC_1D ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),         Intent(in) :: ID
       Procedure ( Integration_Function_1D ), Pointer :: Func
       Real(KIND=rkind)                               :: ans
     End Function MC_1D
!
     Module Pure Function MC_MD ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),         Intent(in) :: ID
       Procedure ( Integration_Function_MD ), Pointer :: Func
       Real(KIND=rkind)                               :: ans
     End Function MC_MD
!
!****************************************************************************************************
!
  End Interface
!
!****************************************************************************************************
!
End Module integration_data_mod
