Submodule ( integration_data_mod ) integrate_smod
!
  Use kind_parameters_mod
!
  Implicit None
!
Contains
!
!****************************************************************************************************
!
  Module Procedure Func_Integrate_1D
!
     Integer(KIND=ikind)           :: i
!
     If ( ID%Method_Set  .and.  ID%ABN_Set ) Then
!
        If ( ( ID%Method .ge. ID%Method_F_First )  .and.  ( ID%Method .le. ID%Method_F_Last ) ) Then
           If ( Allocated ( ID%X ) ) Deallocate ( ID%X, ID%Y )
           Allocate ( ID%X(ID%N), ID%Y(ID%N) )
           Do i = 1, ID%N
              ID%X(i) = ID%A + ( real(i-1) * ( ID%B - ID%A ) / real(ID%N-1) )
              If ( ID%Method .ne. ID%PW_Gauss ) Then
                 ID%Y(i) = Func ( ID%X(i) )
              End If
           End Do
        End If
!
        If ( .not. ID%Error ) Then
!
           If      ( ID%Method .eq. ID%Rect_Left   ) Then
              ans = ID%RL ( )
           Else If ( ID%Method .eq. ID%Rect_Right  ) Then
              ans = ID%RR ( )
           Else If ( ID%Method .eq. ID%Trap        ) Then
              ans = ID%TP ( )
           Else If ( ID%Method .eq. ID%Hermit      ) Then
              ans = ID%HT ( )
           Else If ( ID%Method .eq. ID%Simpson1    ) Then
              ans = ID%S1 ( )
           Else If ( ID%Method .eq. ID%Simpson2    ) Then
              ans = ID%S2 ( )
           Else If ( ID%Method .eq. ID%PW_Gauss    ) Then
              ans = ID%PWG ( Func )
           Else If ( ID%Method .eq. ID%Gauss       ) Then
              ans = ID%GA ( Func )
           Else If ( ID%Method .eq. ID%Monte_Carlo ) Then
              ans = ID%MC_1D ( Func )
           Else
              Write (*,'(a,i2)') 'Func_Integrate_1D: Invalid Method = ', ID%Method
              ID%Error = .true.
           End If
!
           If ( ID%Error ) Then
              Write (*,'(a)') 'Func_Integrate_1D Failed'
              ans = -HUGE(1.0_rkind)
           End If
!
        Else
!
           ans = -HUGE(1.0_rkind)
!
        End If
!
     Else
!
        Write (*,'(a)') 'Func_Integerate_1D: Either Method or ABN not set, please set them'
        ans = -HUGE(1.0_rkind)
!
     End If
!
  End Procedure Func_Integrate_1D
!
!****************************************************************************************************
!
  Module Procedure Func_Integrate_MD
!
     Integer(KIND=ikind)           :: i
!
     If ( ID%Method_Set  .and.  ID%ABN_Set ) Then
!
        If ( .not. ID%Error ) Then
!
           If      ( ID%Method .eq. ID%Monte_Carlo  ) Then
              ans = ID%MC_MD ( Func )
           Else
              Write (*,'(a,i2)') 'Func_Integrate_MD: Invalid Method = ', ID%Method
              ID%Error = .true.
           End If
!
           If ( ID%Error ) Then
              Write (*,'(a)') 'Func_Integrate_MD Failed'
              ans = -HUGE(1.0_rkind)
           End If
!
        Else
!
           ans = -HUGE(1.0_rkind)
!
        End If
!
     Else
!
        Write (*,'(a)') 'Func_Integate_MD: Either Method or ABN not set, please set them'
        ans = -HUGE(1.0_rkind)
!
     End If
!
  End Procedure Func_Integrate_MD
!
!****************************************************************************************************
!
  Module Procedure XY_Integrate
!
     If ( ID%Method_Set ) Then
!
        If ( Size(X) .eq. Size(Y) ) Then
!
           ID%N = Size(X)
           If ( Allocated ( ID%X ) ) Deallocate ( ID%X, ID%Y )
           Allocate ( ID%X(ID%N), ID%Y(ID%N) )
           ID%X = X
           ID%Y = Y
!
           If ( .not. ID%Error ) Then
!
              If      ( ID%Method .eq. ID%Rect_Left  ) Then
                 ans = ID%RL ( )
              Else If ( ID%Method .eq. ID%Rect_Right ) Then
                 ans = ID%RR ( )
              Else If ( ID%Method .eq. ID%Trap       ) Then
                 ans = ID%TP ( )
              Else If ( ID%Method .eq. ID%Hermit     ) Then
                 ans = ID%HT ( )
              Else If ( ID%Method .eq. ID%Simpson1   ) Then
                 ans = ID%S1 ( )
              Else If ( ID%Method .eq. ID%Simpson2   ) Then
                 ans = ID%S2 ( )
              Else
                 Write(*,'(a,i2)') 'XY_Integrate: Invalid Method = ', ID%Method
                 ID%Error = .true.
              End If
!
              If ( ID%Error ) Then
                 Write (*,'(a)') 'XY_Integrate Failed'
                 ans = -HUGE(1.0_rkind)
              End If
!
           Else
!
              ans = -HUGE(1.0_rkind)
!
           End If
!
        Else
!
           Write (*,'(a)') 'XY_Integrate: Size of X and Y do not match'
           ans = -HUGE(1.0_rkind)
!
        End If
!
     Else
!
        Write (*,'(a)') 'XY_Integrate: Method not set, please set Method'
        ans = -HUGE(1.0_rkind)
!
     End If
!
  End Procedure XY_Integrate
!
!****************************************************************************************************
!
  Module Procedure RL
    Integer(KIND=ikind) :: i
    ans = 0.0_rkind
    Do i = 2, ID%N
       ans = ans + ( ID%Y(i) * ( ID%X(i) - ID%X(i-1) ) )
    End Do
  End Procedure RL
!
!====================================================================================================
!
  Module Procedure RR
    Integer(KIND=ikind) :: i
    ans = 0.0_rkind
    Do i = 2, ID%N
       ans = ans + ( ID%Y(i-1) * ( ID%X(i) - ID%X(i-1) ) )
    End Do
  End Procedure RR
!
!====================================================================================================
!
  Module Procedure TP
    Integer(KIND=ikind) :: i
    ans = 0.0_rkind
    Do i = 2, ID%N
       ans = ans + ( ( ID%Y(i) + ID%Y(i-1) ) * ( ID%X(i) - ID%X(i-1) ) / 2.0_rkind )
    End Do
  End Procedure TP
!
!====================================================================================================
!
  Module Procedure HT
!
    Use pchip_mod
!
    Integer(KIND=ikind)                         :: i, ierr
    Real(KIND=rkind), Allocatable, Dimension(:) :: D
    Real(KIND=rkind),              Dimension(1) :: wk
!
    ans = 0.0_rkind
!
    Allocate ( D(ID%N) )
    Call dpchez ( ID%N, ID%X, ID%Y, D, .false., wk, 1, ierr )
    If ( ierr .lt. 0 ) Then
       Write (*,'(a,i5)') 'HT/DPCHEZ IERR: ', ierr
       ID%Error = .true.
    Else
       ans = dpchqa ( ID%N, ID%X, ID%Y, D, ID%A, ID%B, ierr )
       If ( ierr .lt. 0 ) Then
          Write (*,'(a,i5)') 'HT/DPCHQA IERR: ', ierr
          ID%Error = .true.
       End If
    End If
    Deallocate ( D )
!
  End Procedure HT
!
!====================================================================================================
!
  Module Procedure S1
!
    Integer(KIND=ikind) :: i
    Real(KIND=rkind)    :: O, E
!
    ans = 0.0_rkind
!
    If ( mod(ID%N,2) .ne. 0 ) Then
!
       Write (*,'(a)') 'S1: N is not even'
       ID%Error = .true.
!
    Else
!
       E = 0.0_rkind
       Do i = 2, ID%N-1, 2
          E = E + ID%Y(i)
       End Do
       O = 0.0_rkind
       Do i = 3, ID%N-1, 2
          O = O + ID%Y(i)
       End Do
       ans = (ID%X(2)-ID%X(1))/3.0_rkind * ( ID%Y(1) + ID%Y(ID%N) + 4.0_rkind*E + 2.0_rkind*O )
!
    End If
!
  End Procedure S1
!
!====================================================================================================
!
  Module Procedure S2
!
    Integer(KIND=ikind) :: i
    Real(KIND=rkind)    :: F1, F2, F3
!
    ans = 0.0_rkind
!
    If ( mod(ID%N,3) .ne. 0 ) Then
!
       Write(*,'(a)') 'S2: N is not a multiple of 3'
       ID%Error = .true.
!
    Else
!
       F1 = 0.0_rkind
       Do i = 2, ID%N-1, 3
          F1 = F1 + ID%Y(i)
       End Do
       F2 = 0.0_rkind
       Do i = 3, ID%N-1, 3
          F2 = F2 + ID%Y(i)
       End Do
       F3 = 0.0_rkind
       Do i = 4, ID%N-1, 3
          F3 = F3 + ID%Y(i)
       End Do
       ans = 3.0_rkind*(ID%X(2)-ID%X(1))/8.0_rkind * ( ID%Y(1) + ID%Y(ID%N) + 3.0_rkind*(F1+F2) + 2.0_rkind*F3 )
!
    End If
!
  End Procedure S2
!
!====================================================================================================
!
  Module Procedure PWG
!
    Integer(KIND=ikind)            :: i, k
    Real(KIND=rkind), Dimension(5) :: U = [ 0.425562830509180_rkind, 0.28330230293537_rkind, 0.160295215850488_rkind, 0.067468316655508_rkind, 0.013046735741414_rkind ]
    Real(KIND=rkind), Dimension(5) :: R = [ 0.147762112357376_rkind, 0.13463335965499_rkind, 0.109543181257991_rkind, 0.074725674575290_rkind, 0.033335672154344_rkind ]
    Real(KIND=rkind)               :: delta, uu
!
    ans = 0.0_rkind
    delta = ( ID%B - ID%A ) / real(ID%N-1)
!
    Do k = 1, ID%N-1
!
       Do i = 1, 5
          uu = ID%X(k) + ( U(i) * delta )
          ans = ans + ( R(i) * Func(uu) )
       End Do
!
       Do i = 1, 5
          uu = ID%X(k) + ( ( 1.0_rkind - U(i) ) * delta )
          ans = ans + ( R(i) * Func(uu) )
       End Do
!
    End Do
!
    ans = ans * delta
!
  End Procedure PWG
!
!====================================================================================================
!
  Module Procedure GA
!
    Integer(KIND=ikind) :: i
!
    Call ID%gauleg()
!
    ans = 0.0_rkind
    Do i = 1, ID%N
       ans = ans + ( ID%WG(i)*Func(ID%XG(i)) )
    End Do
!
  End Procedure GA
!
!====================================================================================================
!
  Module Procedure MC_1D
!
     Use iso_fortran_env, only : ou => output_unit
     Use random_number_data_mod
!
     Integer(KIND=ikind)         :: i, cnt
     Real(KIND=rkind)            :: sum_f, sum_f2, volume, f
     Logical                     :: debug
     Type ( Random_Number_Data ) :: RND
!
     If ( Present(debug_out) ) Then
        debug = debug_out
     Else
        debug = .false.
     End If
!
     sum_f  = 0.0_rkind
     sum_f2 = 0.0_rkind
     volume = ID%B - ID%A
!
     If ( debug ) Then
        cnt = 0_ikind
        Write (ou,*)
        Write ( ou, '(a15,i10)', advance='no' ) adjustl('Samples: '), cnt
        Flush ( ou )
        Write ( ou, '(a1)', advance='no' ) achar(13)
        Flush ( ou )
     End If
!
     Do i = 1, ID%N
!
        f = Func ( ID%A + RND%RN() * ( ID%B - ID%A ) )
        sum_f  = sum_f  + ( f   )
        sum_f2 = sum_f2 + ( f*f )
!
        If ( debug ) Then
           cnt = cnt + 1_ikind
           If ( mod(cnt,10000_ikind) .eq. 0_ikind ) Then
              Write ( ou, '(a15,i10)', advance='no' ) adjustl('Samples: '), cnt
              Flush ( ou )
              Write ( ou, '(a1)', advance='no' ) achar(13)
              Flush ( ou )
           End If
        End If
!
     End Do
!
     ans        = volume * ( sum_f / real(ID%N) )
     ID%Std_Err = volume * sqrt ( max ( 0.0_rkind, ( sum_f2 / real(ID%N) - ( sum_f / real(ID%N) )**2 ) / real(ID%N-1_ikind) ) )
!
  End Procedure MC_1D
!
!====================================================================================================
!
  Module Procedure MC_MD
!
     Use iso_fortran_env, only : ou => output_unit
     Use random_number_data_mod
!
     Integer(KIND=ikind)                         :: i, j, cnt
     Real(KIND=rkind)                            :: sum_f, sum_f2, volume, f
     Real(KIND=rkind), Allocatable, Dimension(:) :: points
     Logical                                     :: debug
     Type ( Random_Number_Data )                 :: RND
!
     If ( Present(debug_out) ) Then
        debug = debug_out
     Else
        debug = .false.
     End If
!
     Allocate ( points        (ID%Dimen) )
     sum_f  = 0.0_rkind
     sum_f2 = 0.0_rkind
     volume = product ( ID%B_MD - ID%A_MD )
!
     If ( debug ) Then
        cnt = 0_ikind
        Write (ou,*)
        Write ( ou, '(a15,i10)', advance='no' ) adjustl('Samples: '), cnt
        Flush ( ou )
        Write ( ou, '(a1)', advance='no' ) achar(13)
        Flush ( ou )
     End If
!
     Do i = 1, ID%N
!
        Do j = 1, ID%Dimen
           points(j) = ID%A_MD(j) + RND%RN() * ( ID%B_MD(j) - ID%A_MD(j) )
        End Do
        f = Func ( points )
        sum_f  = sum_f  + ( f   )
        sum_f2 = sum_f2 + ( f*f )
!
        If ( debug ) Then
           cnt = cnt + 1_ikind
           If ( mod(cnt,10000_ikind) .eq. 0_ikind ) Then
              Write ( ou, '(a15,i10)', advance='no' ) adjustl('Samples: '), cnt
              Flush ( ou )
              Write ( ou, '(a1)', advance='no' ) achar(13)
              Flush ( ou )
           End If
        End If
!
     End Do
!
     ans        = volume * ( sum_f / real(ID%N) )
     ID%Std_Err = volume * sqrt ( max ( 0.0_rkind, ( sum_f2 / real(ID%N) - ( sum_f / real(ID%N) )**2 ) / real(ID%N-1_ikind) ) )
!
  End Procedure MC_MD
!
!====================================================================================================
!
!****************************************************************************************************
!
End Submodule integrate_smod
