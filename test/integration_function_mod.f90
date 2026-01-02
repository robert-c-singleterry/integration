Module integration_function_mod
!
  Use kind_parameters_mod
!
  Implicit None
!
  Private
  Public :: Pi_Func
!
  Interface
!
     Module Function Pi_Func ( x ) Result ( ans )
       Implicit None
       Real(KIND=rkind), Intent(in) :: x
       Real(KIND=rkind)             :: ans
     End Function Pi_Func
!
  End Interface
!
End Module integration_function_mod
