Submodule ( integration_data_mod ) gauleg_smod
  Use kind_parameters_mod
  Implicit None
Contains
!
  Module Procedure gauleg
!
     Real(KIND=rkind), Parameter :: EPS=3.0e-14_rkind, pi=4.0_rkind*atan(1.0_rkind)
     Integer(KIND=ikind)         :: i, j, m
     Real(KIND=rkind)            :: p1, p2, p3, pp, xl, xm, z, z1
!
     If ( Allocated(ID%XG) ) Deallocate ( ID%XG, ID%WG )
     Allocate ( ID%XG(ID%N) )
     Allocate ( ID%WG(ID%N) )
!
     m  = (ID%N+1) / 2
     xm = 0.5_rkind * (ID%B+ID%A)
     xl = 0.5_rkind * (ID%B-ID%A)
!
     Do i = 1, m
        z = cos ( pi * (real(i)-0.25_rkind) / (ID%N+0.5_rkind) )
!
        Do
           p1 = 1.0_rkind
           p2 = 0.0_rkind
           Do j = 1, ID%N
              p3 = p2
              p2 = p1
              p1 = ((2.0_rkind*real(j)-1.0_rkind)*z*p2-(real(j)-1.0_rkind)*p3)/real(j)
           End do
           pp = ID%N * (z*p1-p2) / (z*z-1.0_rkind)
           z1 = z
           z  = z1 - p1/pp
           If ( abs(z-z1) .le. EPS ) Exit
        End Do
!
        ID%XG(i)        = xm - xl*z
        ID%XG(ID%N+1-i) = xm + xl*z
        ID%WG(i)        = 2.0_rkind * xl / ((1.0_rkind-z*z)*pp*pp)
        ID%WG(ID%N+1-i) = ID%WG(i)
!
     End Do
!
!  (C) Copr. 1986-92 Numerical Recipes Software =91`.
!  Modified for Fortran 2018 standards and the integration_data_mod.f90 system
!
  End Procedure gauleg
!
End Submodule gauleg_smod
