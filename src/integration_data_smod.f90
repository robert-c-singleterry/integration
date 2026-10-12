Submodule ( integration_data_mod ) integration_data_smod
!
  Implicit None
!
Contains
!
  Module Procedure Convert_Method_2_Name
     If ( ( method .ge. ID%Method_First )  .and.  ( method .le. ID%Method_Last ) ) Then
        cmethod = ID%CMethods(method)
     End If
  End    Procedure Convert_Method_2_Name
!
End Submodule integration_data_smod
