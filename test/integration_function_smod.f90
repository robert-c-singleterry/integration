Submodule ( integration_function_mod ) integration_function_smod
!
  Implicit None
!
Contains
!
  Module Procedure Pi_Func
    ans = 4.0_rkind / ( 1.0_rkind + x*x )
  End Procedure Pi_Func
!
End Submodule integration_function_smod
