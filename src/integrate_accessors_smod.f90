Submodule ( integration_data_mod ) integrate_accessors_smod
!
  Implicit None
!
Contains
!
!****************************************************************************************************
!
  Module Procedure set_ABN_1D
!
     ID%Method_Set = .false.
     ID%ABN_Set    = .false.
     ID%Error      = .false.
!
     If ( A .lt. B ) Then
        ID%A = A
        ID%B = B
     Else If ( A .gt. B ) Then
        ID%A = B
        ID%B = A
     Else
        Write (*,'(a,1pe14.7)') 'set_ABN_1D: A=B', A
        ID%Error = .true.
        Return
     End If
!
     ID%Dimen = 1_ikind
!
     ID%N = N
     If ( ID%N .le. 1_ikind ) Then
        Write (*,'(a)') 'set_ABN_1D: N <= 1'
        ID%Error = .true.
        Return
     End If
!
     ID%ABN_Set = .true.
!
  End Procedure set_ABN_1D
!
!****************************************************************************************************
!
  Module Procedure set_ABN_MD
!
     Integer(KIND=ikind) :: d
!
     ID%Method_Set = .false.
     ID%ABN_Set    = .false.
     ID%Error      = .false.
!
     If ( Size(A) .ne. Size(B) ) Then
!
        Write (*,'(a)') 'set_ABN_MD: Dimensions for A and B values do not match'
        ID%Error = .true.
        Return
!
     Else
!
        ID%Dimen = Size ( A )
        If ( Allocated ( ID%A_MD ) ) Deallocate ( ID%A_MD )
        If ( Allocated ( ID%B_MD ) ) Deallocate ( ID%B_MD )
        Allocate ( ID%A_MD(ID%Dimen) )
        Allocate ( ID%B_MD(ID%Dimen) )
        Do d = 1, ID%Dimen
           If ( A(d) .lt. B(d) ) Then
              ID%A_MD(d) = A(d)
              ID%B_MD(d) = B(d)
           Else If ( A(d) .gt. B(d) ) Then
              ID%A_MD(d) = B(d)
              ID%B_MD(d) = A(d)
           Else
              Write (*,'(a,1pe14.7,a,i3)') 'set_ABN_MD: A=B', ID%A_MD(d), ' for dimension ', d
              ID%Error = .true.
              Return
           End If
        End Do
!
        ID%N = Samples
        If ( ID%N .le. 1_ikind ) Then
           Write (*,'(a)') 'set_ABN_MD: Samples <= 1'
           ID%Error = .true.
           Return
        End If
!
        ID%ABN_Set = .true.
!
     End If
!
  End Procedure set_ABN_MD
!
!****************************************************************************************************
!
  Module Procedure set_Method
!
     ID%Method_Set = .false.
!
     If ( ID%ABN_set ) Then
!
        If ( Method .ge. ID%Method_First  .and.  Method .le. ID%Method_Last ) Then
           ID%Method = Method
        Else
           Write (*,'(3(a,i4))') 'Input Method (', Method, ') must be between ',ID%Method_First, ' and ', ID%Method_Last
           ID%Error = .true.
           Return
        End If
!
        If ( ID%Method .eq. ID%Gauss ) Then
           Call ID%gauleg()
        End If
!
        If ( ID%Method .eq. ID%Monte_Carlo ) Then
           If ( .not. ID%RND%set_Seed ( 1234567890_ikind ) ) Then
              Write ( *, '(a)' ) 'set_Method: set_Seed failed'
              ID%Error = .true.
              Return
           End If
        End If
!
        ID%Method_Set = .true.
!
     Else
!
        Write ( *, '(a)' ) 'set_Method: set_ABN not used first'
        ID%Error = .true.
        Return
!
     End If
!
  End Procedure set_Method
!
!****************************************************************************************************
!
  Module Procedure get_First_Method
     method = ID%Method_First
  End    Procedure get_First_Method
!
  Module Procedure get_Last_Method
     method = ID%Method_Last
  End    Procedure get_Last_Method
!
  Module Procedure get_First_Table_Method
     method = ID%Method_XY_First
  End    Procedure get_First_Table_Method
!
  Module Procedure get_Last_Table_Method
     method = ID%Method_XY_Last
  End    Procedure get_Last_Table_Method
!
  Module Procedure get_First_Function_Method
     method = ID%Method_F_First
  End    Procedure get_First_Function_Method
!
  Module Procedure get_Last_Function_Method
     method = ID%Method_F_Last
  End    Procedure get_Last_Function_Method
!
!****************************************************************************************************
!
  Module Procedure get_Rectangular_Left
     method = ID%Rect_Left
  End    Procedure get_Rectangular_Left
!
  Module Procedure get_Rectangular_Right
     method = ID%Rect_Right
  End    Procedure get_Rectangular_Right
!
  Module Procedure get_Trapezoid
     method = ID%Trap
  End    Procedure get_Trapezoid
!
  Module Procedure get_Cubic_Hermit
     method = ID%Hermit
  End    Procedure get_Cubic_Hermit
!
  Module Procedure get_Simpsons_One_Third
     method = ID%Simpson1
  End    Procedure get_Simpsons_One_Third
!
  Module Procedure get_Simpsons_Three_Eights
     method = ID%Simpson2
  End    Procedure get_Simpsons_Three_Eights
!
  Module Procedure get_Piecewise_Gauss_2
     method = ID%PW2_Gauss
  End    Procedure get_Piecewise_Gauss_2
!
  Module Procedure get_Piecewise_Gauss_10
     method = ID%PW10_Gauss
  End    Procedure get_Piecewise_Gauss_10
!
  Module Procedure get_Gauss
     method = ID%Gauss
  End    Procedure get_Gauss
!
  Module Procedure get_Monte_Carlo
     method = ID%Monte_Carlo
  End    Procedure get_Monte_Carlo
!
!****************************************************************************************************
!
  Module Procedure get_Romberg_Converged
     ans = ID%Romberg_Converged
  End    Procedure get_Romberg_Converged
!
  Module Procedure get_Romberg_Tolerance
     ans = ID%Romberg_Tolerance
  End    Procedure get_Romberg_Tolerance
!
  Module Procedure get_Romberg_N
     ans = ID%N
  End    Procedure get_Romberg_N
!
!****************************************************************************************************
!
  Module Procedure get_Error
     error = ID%Error
  End Procedure get_Error
!
!****************************************************************************************************
!
End Submodule integrate_accessors_smod
