Submodule ( integration_data_mod ) gauleg_smod
  Use kind_parameters_mod
  Implicit None
Contains
!
  Module Procedure gauleg
!
     Real(KIND=srkind), Parameter :: EPS=3.0e-14_srkind
     Integer(KIND=ikind)         :: i, j, m
     Real(KIND=srkind)            :: p1, p2, p3, pp, xl, xm, z, z1, pi
!
     pi = 4.0_srkind*atan(1.0_srkind)
!
     If ( Allocated(ID%XG) ) Deallocate ( ID%XG, ID%WG )
     Allocate ( ID%XG(ID%N) )
     Allocate ( ID%WG(ID%N) )
!
     m  = (ID%N+1) / 2_ikind
     xm = 0.5_srkind * ( Real(ID%B,srkind) + Real(ID%A,srkind) )
     xl = 0.5_srkind * ( Real(ID%B,srkind) - Real(ID%A,srkind) )
!
     Do i = 1, m
        z = cos ( pi * (real(i,srkind)-0.25_srkind) / ( Real(ID%N,srkind) + 0.5_srkind ) )
!
        Do
           p1 = 1.0_srkind
           p2 = 0.0_srkind
           Do j = 1, ID%N
              p3 = p2
              p2 = p1
              p1 = ((2.0_srkind*real(j,srkind)-1.0_srkind)*z*p2-(real(j,srkind)-1.0_srkind)*p3)/real(j,srkind)
           End do
           pp = ID%N * (z*p1-p2) / (z*z-1.0_srkind)
           z1 = z
           z  = z1 - p1/pp
           If ( abs(z-z1) .le. EPS ) Exit
        End Do
!
        ID%XG(i)        = xm - xl*z
        ID%XG(ID%N+1-i) = xm + xl*z
        ID%WG(i)        = 2.0_srkind * xl / ((1.0_srkind-z*z)*pp*pp)
        ID%WG(ID%N+1-i) = ID%WG(i)
!
     End Do
!
!  (C) Copr. 1986-92 Numerical Recipes Software =91`.
!  Modified for Fortran 2018 standards and the integration_data_mod.f90 system
!  Modified by Robert Singleterry to meet requirements for Real128 and the ID user defined type
!
  End Procedure gauleg
!
End Submodule gauleg_smod
