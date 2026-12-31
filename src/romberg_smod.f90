Submodule ( integration_data_mod ) romberg_smod
!
  Implicit None
!
Contains
!
  Module Procedure Romberg
!
     Integer(KIND=ikind), Parameter                  :: Max_Extrapolations = 30
!
     Integer(KIND=ikind)                             :: i, j
     Real(KIND=rkind)                                :: prev_diag, curr_diag, factor, panel_sum
     Real(KIND=rkind), Dimension(Max_Extrapolations) :: r
!
!
     If ( ID%Method_Set .and. ID%ABN_Set ) Then
!
!****************************************************************************************************
! Check if method is between Method_F_First and Method_F_Last
!    TBD to fix: Must eliminate Simpson's 3/8 rule as the N's must be mod(N,3) and not 2
!****************************************************************************************************
!
        If ( ( ID%Method .ge. ID%Method_F_First )  .and.  ( ID%Method .le. ID%Method_F_Last ) ) Then
!
!****************************************************************************************************
! Eliminate Simpson;'s 3/8 rule
!****************************************************************************************************
!
           If ( ID%Method .eq. ID%Simpson2 ) Then
              Write ( *, '(a)' ) 'Romberg: Simpsons 3/8 rule is not implemented - Romberg algorithm needs to be mod(N,2)=0; 3/8 rule needs to be mod(N,3)=0'
              ID%Error = .true.
              Return
           End If
!
!****************************************************************************************************
! Assume not converged
!****************************************************************************************************
!
           ID%Romberg_Converged = .false.
!
!****************************************************************************************************
! Initialize the extrapolation array
!****************************************************************************************************
!
           r = 0.0_rkind
!
!****************************************************************************************************
! Set up base to extrapolate from ( N = 2 )
!****************************************************************************************************
!
           ID%N = 2_ikind
           If ( ID%Method .eq. ID%Gauss ) Then
              Call ID%Gauleg()
           End If
           r(1) = ID%Integrate ( Func )
           prev_diag = r(1)
!
!****************************************************************************************************
! Loop over Max_Extrapolations or until converged to 
!****************************************************************************************************
!
           Do i = 2, Max_Extrapolations
!
              curr_diag = r(1)
              ID%N = 2_ikind ** i
              If ( ID%Method .eq. ID%Gauss ) Then
                 Call ID%Gauleg()
              End If
              r(1) = ID%Integrate ( Func )
!
!****************************************************************************************************
! In-place 1D Richardson Extrapolation
!****************************************************************************************************
!
              factor = 1.0_rkind
              Do j = 2, i
                 factor = factor * 4.0_rkind
                 panel_sum = ( factor * r(j-1) - curr_diag ) / ( factor - 1.0_rkind )
                 curr_diag = r(j)
                 r(j) = panel_sum
              End Do
!
!****************************************************************************************************
! Check convergence
!****************************************************************************************************
!
              If ( abs ( r(i) - prev_diag ) .le. tol ) Then
                 ans = r(i)
                 ID%Romberg_Converged = .true.
                 ID%Romberg_Tolerance = abs(r(i) - prev_diag)
                 Return
              End If
!
!****************************************************************************************************
! Reset prev_diag
!****************************************************************************************************
!
              prev_diag = r(i)
!
!****************************************************************************************************
! End of Max_Extrapolation loop
!****************************************************************************************************
!
           End Do
!
!****************************************************************************************************
! If not proper method
!****************************************************************************************************
!
        Else
           Write ( *, '(a)' ) 'Romberg: Method not set to a quadrature method'
           ID%Error = .true.
           Return
        End If
!
!****************************************************************************************************
! Method and ABN not set
!****************************************************************************************************
!
     Else
        Write ( *, '(a)' ) 'Romberg: Method, A, and B (N is controlled internally) are not set'
        ID%Error = .true.
        Return
     End If
!
!****************************************************************************************************
! Best value after not converging
!****************************************************************************************************
!
     ans = r(Max_Extrapolations)
     ID%Romberg_Tolerance = abs ( ans - prev_diag )
!
  End    Procedure Romberg
!
End Submodule romberg_smod
