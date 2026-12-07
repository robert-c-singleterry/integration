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
  Module Procedure M2_Func
     ans = x(1)**(1.0_rkind/5.0_rkind) + x(2)**(1.0_rkind/5.0_rkind)
  End Procedure M2_Func
!
  Module Procedure M6_Func
     Integer :: i
     ans = 0.0_rkind
     Do i = 1, D
        ans = ans + ( x(i)**(1.0_rkind/5.0_rkind) )
     End Do
  End Procedure M6_Func
!
End Submodule integration_function_smod
