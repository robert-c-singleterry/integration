# Description

This project will integrate a function of 1 variable or an X/Y data table with 8 different methods:

1. Rectangular (left bin boundary)
2. Rectangular (right bin boundary)
3. Trapezoid
4. Cubic Hermit
5. Simpson's 1/3 
6. Simpson's 3/8
7. Piece-wise Gauss (can only be used with a function)
8. Gauss (can only be used with a function)

An abstrasct interface is used to define the function and that interface is defined in this project.  All integration methods use a constant X bin width (except Gauss of course).

# Objects Created

Objectes created
- Integration_Data

Public functions
- Integrate ( Func )
   * Func - Procedure, pointer: a procedure pointer that is of type Integration_Function
- Integrate ( X, Y )
   * X - rkind, alloc, dimen(:): the X data to integrate over.  For the X/Y data table, the values should be [A,B] and there should be N elements in the array.
   * Y - rkind, alloc, dimen(:): The same as X only for the Y values

Public subroutines
- set_ABN ( A, B, N )
   * A - rkind: the lower boundary for integration
   * B - rkind: the upper boundary for integration
   * N - ikind: the number of steps to use or the number of data points in teh X/Y data table
- set_Method ( Method )
   * Method - ikind: One of the public data methods

Public data
- Rect_Left  - ikind: flag for left bin boundary rectangular integration
- Rect_Right - ikind: flag for right bin boundary rectangular integration
- Trap       - ikind: flag for trapezoind integration
- Hermit     - ikind: flag for Cubic Hermit integration
- Simpson1   - ikind: flag for 1/3 Simpson's integration
- Simpson2   - ikind: flag for 3/8 Simpson's integration
- PW_Gauss   - ikind: flag for piece-wise gauss integration
- Gauss      - ikind: flag for gauss integration
- CMethods   - Char(len=32),dimen(1:8): string naming each integration method

Public Procedure Pointers
- Integration_Function

# Use

Main Program:
```fortran
Use kind_parameters_mod
Use integration_data_mod
Use integration_function_mod
!
Integer(KIND=ikind)                         :: N
Real(KIND=rkind)                            :: A, B, ans
Real(KIND=rkind), Allocate, Dimension(:)    :: X, Y
!
Type ( Integration_Data )                   :: ID
!
Procedure ( Integration_Function ), Pointer :: F => null()
!
A =  0.0_rkind
B =  1.0_rkind
N =  100002_ikind
F => Pi_Func
!
! Create the X and Y data tables necessary to integrate Pi_Func(x) => 4/(1+x^2) from A to B = 4.0_rkind*atan(1.0_rkind) or pi
!
Call ID%set_Method ( ID%Trap )
Call ID%set_ABN ( A, B, N )
ans = ID%Integrate ( X, Y )            ! ans = pi +/- tolerance
ans = ID%Integrate ( F )               ! ans = pi +/- tolerance
```

Function module:
```fortran
Module integration_function_mod
!
  Use kind_parameters_mod
!
  Implicit None
!
  Private
  Public :: Pi_Func
!
  Interface
!
     Module Function Pi_Func ( x ) Result ( ans )
       Implicit None
       Real(KIND=rkind), Intent(in) :: x
       Real(KIND=rkind)             :: ans
     End Function Pi_Func
!
  End Interface
!
End Module integration_function_mod
```

Function submodule (NOTE: while the Fortran standard says this submodule name is unimportant to other modules, in FPM, if this submodule has the same name as ANY other submodule, then FPM fails in version 10.1):
```fortran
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
```

# Called Objects

- kind_parameters

# Testing

No extra testing is needed.

# Left to do

1. See if the abstract interface can be move to its own module?
