Module integration_data_mod
!
  Use kind_parameters_mod
!
  Implicit None
!
  Private
  Public :: Integration_Data, Integration_Function
!
  Type Integration_Data
     Private
     Integer(KIND=ikind), Public                 :: Rect_Left=1, Rect_Right=2, Trap=3, Hermit=4, Simpson1=5, Simpson2=6, PW_Gauss=7, Gauss=8
     Integer(KIND=ikind), Public                 :: Method_F_First=1,                                                                Method_F_Last=8
     Integer(KIND=ikind), Public                 :: Method_XY_First=1,                                       Method_XY_Last=6
     Character(LEN=32),   Public, Dimension(1:8) :: CMethods = [ 'Rectangular (left bin boundary) ', &
                                                                 'Rectangular (right bin boundary)', &
                                                                 'Trapezoid                       ', &
                                                                 'Cubic Hermit                    ', &
                                                                 'Simpsons 1/3 Rule               ', &
                                                                 'Simpsons 3/8 Rule               ', &
                                                                 'Piece-Wise Gauss                ', &
                                                                 'Gauss                           '  &
                                                               ]
     Integer(KIND=ikind)                         :: N, Method
     Real(KIND=rkind)                            :: A, B
     Real(KIND=rkind), Allocatable, Dimension(:) :: X, Y, XG, WG
     Logical                                     :: Error, ABN_Set, Method_Set
  Contains
     Procedure, Private :: gauleg, RL, RR, TP, HT, S1, S2, PWG, GA
     Procedure, Public  :: set_ABN
     Procedure, Public  :: set_Method
     Procedure, Private ::              Func_Integrate, XY_Integrate
     Generic,   Public  :: Integrate => Func_Integrate, XY_Integrate
  End Type Integration_Data
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Abstract Interface
     Function Integration_Function ( X ) Result ( ans )
       Use kind_parameters_mod
       Implicit None
       Real(KIND=rkind), Intent(in) :: X
       Real(KIND=rkind)             :: ans
     End Function Integration_Function
  End Interface
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  Interface
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Subroutine set_ABN ( ID, A, B, N )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Real(KIND=rkind),           Intent(in)    :: A, B
       Integer(KIND=ikind),        Intent(in)    :: N
     End Subroutine set_ABN
!
     Module Subroutine set_Method ( ID, Method )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Integer(KIND=ikind),        Intent(in)    :: Method
     End Subroutine set_Method
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function Func_Integrate ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),   Intent(inout) :: ID
       Procedure ( Integration_Function ), Pointer :: Func
       Real(KIND=rkind)                            :: ans
     End Function Func_Integrate
!
     Module Function XY_Integrate ( ID, X, Y ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),                  Intent(inout) :: ID
       Real(KIND=rkind), Allocatable, Dimension(:), Intent(in)    :: X, Y
       Real(KIND=rkind)                                           :: ans
     End Function XY_Integrate
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Subroutine gauleg ( ID )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
     End Subroutine gauleg
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function RL ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Real(KIND=rkind)                          :: ans
     End Function RL
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function RR ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Real(KIND=rkind)                          :: ans
     End Function RR
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function TP ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Real(KIND=rkind)                          :: ans
     End Function TP
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function HT ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Real(KIND=rkind)                          :: ans
     End Function HT
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function S1 ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Real(KIND=rkind)                          :: ans
     End Function S1
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function S2 ( ID ) Result ( ans )
       Implicit None
       Class ( Integration_Data ), Intent(inout) :: ID
       Real(KIND=rkind)                          :: ans
     End Function S2
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function PWG ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),   Intent(inout) :: ID
       Procedure ( Integration_Function ), Pointer :: Func
       Real(KIND=rkind)                            :: ans
     End Function PWG
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
     Module Function GA ( ID, Func ) Result ( ans )
       Implicit None
       Class ( Integration_Data ),   Intent(inout) :: ID
       Procedure ( Integration_Function ), Pointer :: Func
       Real(KIND=rkind)                            :: ans
     End Function GA
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
  End Interface
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
End Module integration_data_mod
