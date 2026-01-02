Submodule ( integration_data_mod ) integrate_accessors_smod
!
  Use kind_parameters_mod
!
  Implicit None
!
Contains
!
  Module Procedure set_ABN
!
     ID%ABN_Set = .false.
!
     If ( ID%Method_Set ) Then
!
        If ( A .lt. B ) Then
           ID%A = A
           ID%B = B
        Else If ( A .gt. B ) Then
           ID%A = B
           ID%B = A
        Else
           Write (*,'(a,1pe14.7)') 'set_ABN: A=B', A
           ID%Error = .true.
        End If
!
        ID%N = N
        If ( ID%N .le. 1_ikind ) Then
           Write (*,'(a)') 'set_ABN: N <= 1'
           ID%Error = .true.
        End If
!
        ID%ABN_Set = .true.
!
     Else
!
        Write (*,'(a)') 'set_Method must be called before set_Method'
        ID%Error = .true.
!
     End If
!
  End Procedure set_ABN
!
  Module Procedure set_Method
!
! Reset all flags
!
     ID%Method_Set = .false.
     ID%ABN_Set    = .false.
     ID%Error      = .false.
!
     If ( Method .ge. ID%Rect_Left  .and.  Method .le. ID%Gauss ) Then
        ID%Method = Method
     Else
        Write (*,'(3(a,i4))') 'Input Method (', Method, ') must be between ',ID%Rect_Left, ' and ', ID%Gauss
        ID%Error = .true.
     End If
!
     ID%Method_Set = .true.
!
  End Procedure set_Method
!
End Submodule integrate_accessors_smod
