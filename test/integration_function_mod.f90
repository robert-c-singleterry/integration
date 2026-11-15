Module integration_function_mod
!
  Use kind_parameters_mod
!
  Implicit None
!
  Private
  Public :: Pi_Func, M2_Func, M6_Func
!
  Interface
!
     Module Pure Function Pi_Func ( x ) Result ( ans )
       Implicit None
       Real(KIND=rkind), Intent(in) :: x
       Real(KIND=rkind)             :: ans
     End Function Pi_Func
!
     Module Pure Function M2_Func ( x, D ) Result ( ans )
       Implicit None
       Integer(KIND=ikind),            Intent(in) :: D
       Real(KIND=rkind), Dimension(D), Intent(in) :: x
       Real(KIND=rkind)                           :: ans
     End Function M2_Func
!
     Module Pure Function M6_Func ( x, D ) Result ( ans )
       Implicit None
       Integer(KIND=ikind),            Intent(in) :: D
       Real(KIND=rkind), Dimension(D), Intent(in) :: x
       Real(KIND=rkind)                           :: ans
     End Function M6_Func
!
  End Interface
!
End Module integration_function_mod
