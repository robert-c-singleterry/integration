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
              If ( ID%Method .ne. ID%Gauss ) Then
                 ID%X(i) = ID%A + ( real(i-1) * ( ID%B - ID%A ) / real(ID%N-1) )
                 If ( .not. ( ( ID%Method .eq. ID%PW2_Gauss )  .or.  ( ID%Method .eq. ID%PW10_Gauss ) ) ) Then
                    ID%Y(i) = Func ( ID%X(i) )
                 End If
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
           Else If ( ID%Method .eq. ID%PW2_Gauss   ) Then
              ans = ID%PWG2 ( Func )
           Else If ( ID%Method .eq. ID%PW10_Gauss  ) Then
              ans = ID%PWG10 ( Func )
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
     Integer(KIND=ikind) :: i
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
  Module Procedure PWG2
!
    Integer(KIND=ikind)                          :: j, k
!
    Real(KIND=srkind), Parameter                 :: U = sqrt(3.0_srkind) / 3.0_srkind
    Real(KIND=srkind), Parameter                 :: R = 1.0_srkind         ! NOT USED
!
    Real(KIND=srkind)                            :: delta, a, b, c, d, t, v, INT
    Real(KIND=srkind), Allocatable, Dimension(:) :: pieces, x, w
!
    Allocate ( x(2), source=0.0_srkind )
    x(1) = +U
    x(2) = -U
!
    Allocate ( w(2), source=0.0_srkind )
    w(1) = R
    w(2) = R
!
    delta = ( Real(ID%B,srkind) - Real(ID%A,srkind) ) / Real(ID%N,srkind)
    Allocate ( pieces(ID%N+1_ikind), source=0.0_srkind ) 
    Do j = 1, ID%N + 1_ikind
       pieces(j) = Real(ID%A,srkind) + ( Real(j-1_ikind,srkind) * delta )
    End Do
!
    INT = 0.0_srkind
    Do j = 1, ID%N
       a = pieces(j)
       b = pieces(j+1)
       c = ( b + a ) / 2.0_srkind
       d = ( b - a ) / 2.0_srkind
       Do k = 1, 2
          v = d * x(k) + c
          t = d * w(k)
          INT = INT + ( t * Func(Real(v,rkind)) )
       End Do
    End Do
!
    Deallocate ( pieces, x, w )
!
    ans = Real(INT,rkind)
!
  End Procedure PWG2
!
!====================================================================================================
!
  Module Procedure PWG10
!
    Integer(KIND=ikind)                          :: j, k
!
    Real(KIND=srkind), Parameter,   Dimension(5) :: U = [ 0.148874338981631210884826001129719985_srkind, &
                                                          0.433395394129247190799265943165784162_srkind, &
                                                          0.679409568299024406234327365114873576_srkind, &
                                                          0.865063366688984510732096688423493049_srkind, &
                                                          0.973906528517171720077964012084452053_srkind  &
                                                        ]
    Real(KIND=srkind), Parameter,   Dimension(5) :: R = [ 0.295524224714752870173892994651338329_srkind, &
                                                          0.269266719309996355091226921569469353_srkind, &
                                                          0.219086362515982043995534934228163192_srkind, &
                                                          0.149451349150580593145776339657697332_srkind, &
                                                          0.0666713443086881375935688098933317929_srkind &
                                                        ]
!
    Real(KIND=srkind)                            :: delta, a, b, c, d, t, v, INT
    Real(KIND=srkind), Allocatable, Dimension(:) :: pieces, x, w
!
    Allocate ( x(10), source=0.0_srkind )
    Do k = 1, 5
       x(k) = -U(5-k+1)
    End Do
    Do k = 6, 10
       x(k) = U(k-5)
    End Do
!
    Allocate ( w(10), source=0.0_srkind )
    Do k = 1, 5
       w(k) = R(5-k+1)
    End Do
    Do k = 6, 10
       w(k) = R(k-5)
    End Do
!
    delta = ( Real(ID%B,srkind) - Real(ID%A,srkind) ) / Real(ID%N,srkind)
    Allocate ( pieces(ID%N+1_ikind), source=0.0_srkind ) 
    Do j = 1, ID%N + 1_ikind
       pieces(j) = Real(ID%A,srkind) + ( Real(j-1_ikind,srkind) * delta )
    End Do
!
    INT = 0.0_srkind
    Do j = 1, ID%N
       a = pieces(j)
       b = pieces(j+1)
       c = ( b + a ) / 2.0_srkind
       d = ( b - a ) / 2.0_srkind
       Do k = 1, 10
          v = d * x(k) + c
          t = d * w(k)
          INT = INT + ( t * Func(Real(v,rkind)) )
       End Do
    End Do
!
    Deallocate ( pieces, x, w )
!
    ans = Real(INT,rkind)
!
  End Procedure PWG10
!
!====================================================================================================
!
  Module Procedure GA
!
     Integer(KIND=ikind) :: i
     Real(KIND=srkind)   :: c, d, x, w, INT
!
    Call ID%gauleg()
!
    INT = 0.0_rkind
    c = ( Real(ID%B,srkind) + Real(ID%A,srkind) ) / 2.0_srkind
    d = ( Real(ID%B,srkind) - Real(ID%A,srkind) ) / 2.0_srkind
    Do i = 1, ID%N
       INT = INT + ( ID%WG(i) * Func(Real(ID%XG(i),rkind)) )
    End Do
!
    ans = Real(INT,rkind)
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
     Integer(KIND=ikind)         :: i, cnt, seed = 1234567890_ikind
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
     f = RND%RN(seed)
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
     If ( RND%get_RN_Init () ) Then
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
     Else
        Error Stop "MC_1D: Random Number Generator did not initialize"
     End If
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
     Integer(KIND=ikind)                         :: i, j, cnt, seed = 1234567890_ikind
     Real(KIND=rkind)                            :: sum_f, sum_f2, volume, f, r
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
     f = RND%RN(seed)
!
     Allocate ( points (ID%Dimen) )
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
     If ( RND%get_RN_Init () ) Then
!
        Do i = 1, ID%N
!
           Do j = 1, ID%Dimen
              r = RND%RN()
              points(j) = ID%A_MD(j) + r * ( ID%B_MD(j) - ID%A_MD(j) )
           End Do
           f = Func ( points, ID%Dimen )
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
        Deallocate ( points )
!
     Else
        Error Stop "MC_MD: Random Number Generator did not initialize"
     End If
!
  End Procedure MC_MD
!
!====================================================================================================
!
End Submodule integrate_smod
