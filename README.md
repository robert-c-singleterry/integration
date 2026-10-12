# Description

This project will

- integrate a function of 1 variable or an X/Y data table using these methods:

1. Rectangular (left bin boundary)
2. Rectangular (right bin boundary)
3. Trapezoid
4. Cubic Hermit
5. Simpson's 1/3 rule
6. Simpson's 3/8 rule
7. Piece-wise Gauss (can only be used with a function but needs X-values)
8. Gauss (can only be used with a function)
9. Monte Carlo (can only be used with a function and is reproducible across runs)

- integrate a function of multiple variables using these methods:

1. Monte Carlo (reproducible across runs)

The piecewise gauss method uses the 5 gauss points between each input x value to determine the integral value.

Abstrasct interfaces are used to define the functions and those interfaces are defined in this project.  The 1D interface uses a X value to get a f(x) value.  The multi-dimension (MD) interface uses an array of X values, where the array index represents the dimension of the independfant variable, to get an array of f(x) values.

# Objects Created

## Objectes created
- Integration_Data
- Integration_Function_1D
- Integration_Function_MD

## Public functions
- Integrate ( Func )
   * Func   - Procedure,ptr: a procedure pointer that is of type Integration_Function_1D for a 1D integration
   * Result - rkind: the integral value
- Integrate ( Func, D )
   * Func   - Procedure,ptr: a procedure pointer that is of type Integration_Function_MD for a multi-dimensional integration
   * Dimen  - ikind: the dimension of the function being integrated
   * Result - rkind: the integral value
- Integrate ( X, Y )
   * X      - rkind, alloc, dimen(:): the X data to integrate over.  For the X/Y data table, the values should be [A,B] and there should be N elements in the array.
   * Y      - rkind, alloc, dimen(:): The same as X only for the Y values
   * Result - rkind: the integral value
- Convert_Method_2_Name ( Method )
   * Method - ikind: the method number (one of the get_[methods])
   * Result - char: The user readable name, character string, of the method number
- get_Rectangular_Left()
   * Result - ikind: the integration method number for Rectangular Left
- get_Rectangular_Right()
   * Result - ikind: the integration method number for Rectangular Right
- get_Trapezoid()
   * Result - ikind: the integration method number for Trapezoid
- get_Cubic_Hermit()
   * Result - ikind: the integration method number for Cubic Hermit
- get_Simpsons_One_Third()
   * Result - ikind: the integration method number for 1/3 Simpons rule
- get_Simpsons_Three_Eighths()
   * Result - ikind: the integration method number for 3/8 Simpons rule
- get_Piecewise_Gauss()
   * Result - ikind: the integration method number for Piecewise Guass
- get_Gauss()
   * Result - ikind: the integration method number for Guass
- get_Monte_Carlo()
   * Result - ikind: the integration method number for Monte Carlo

## Public subroutines
- set_ABN ( A, B, N )
   * A - rkind: the lower boundary for integration
   * B - rkind: the upper boundary for integration
   * N - ikind: the number of steps to use or the number of data points in teh X/Y data table
- set_ABN ( A, B, Samples )
   * A       - rkind,alloc(:): the lower boundaries for integration for each dimension
   * B       - rkind,alloc(:): the upper boundaries for integration for each dimension
   * Samples - ikind,: the number of samples to use in the Monte Carlo
- set_Method ( Method )
   * Method - ikind: One of the get_[methods] above

## Public data
- none

# Use

Main Program:
```fortran
Use kind_parameters_mod
Use integration_data_mod
Use integration_function_mod
!
Real(KIND=srkind)                              :: PI     = 4.0_srkind * atan ( 1.0_srkind )
Real(KIND=srkind)                              :: MD_ans = 8.0_srkind / 3.0_srkind
!
Integer(KIND=ikind)                            :: N, D, Samples
Real(KIND=rkind)                               :: A, B, ans
Real(KIND=rkind), Allocate, Dimension(:)       :: X, Y, A_MD, B_MD
!
Type ( Integration_Data )                      :: ID
!
Procedure ( Integration_Function_1D ), Pointer :: F1 => null()
Procedure ( Integration_Function_MD ), Pointer :: FM => null()
!
A  =  0.0_rkind
B  =  1.0_rkind
N  =  100002_ikind
F1 => Pi_Func
!
! Create the X and Y data tables necessary to integrate Pi_Func(x) => 4/(1+x^2) from A to B with a value of 4.0_srkind*atan(1.0_srkind)
!
Call ID%set_Method ( ID%get_Trapezoid() )
Call ID%set_ABN ( A, B, N )
ans = ID%Integrate ( X, Y )            ! ans = pi +/- tolerance
ans = ID%Integrate ( F1 )              ! ans = pi +/- tolerance
!
! The answer to this function is 8/3.
!
D = 2
Allocate ( A_MD(D), source=[-1.0_rkind,-2.0_rkind] )
Allocate ( B_MD(D), source=[+1.0_rkind,+2.0_rkind] )
Samples = 1000000_ikind
FM => MD_Func
!
Call ID%set_Method ( ID%get_Monte_Carlo() )
Call ID%set_ABN ( A_MD, B_MD, Samples )
ans = ID%Integrate ( FM, D )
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
  Public :: Pi_Func, MD_Func
!
  Interface
!
     Module Function Pi_Func ( x ) Result ( ans )
       Implicit None
       Real(KIND=rkind), Intent(in) :: x
       Real(KIND=rkind)             :: ans
     End Function Pi_Func
!
     Module Function MD_Func ( x ) Result ( ans )
       Implicit None
       Real(KIND=rkind), Dimension(:), Intent(in) :: x
       Real(KIND=rkind)                           :: ans
     End Function MD_Func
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
  Module Procedure MD_Func
    ans = x(1)*x(1) + x(2)*x(2)*x(2)
  End Procedure MD_Func
!
End Submodule integration_function_smod
```

The fastest method for this function is the Piecewise Gauss method where the number of nodes is 2 (A and B).  The most accurate method for this function is the Cubic Hermit method where the number of function evaluations is 100002.

# Called Objects

- kind_parameters_mod
- random_number_data_mod

# Testing

No extra testing is needed as the result is analytically determined and PI = 4.0*atan(1.0)

# Left to do

1. 2D and 3D Func and X/Y table data for each and other methods
2. Interpolate the X/Y table data, up to 3D, for the Monte Carlo method
3. make work for AVX
4. make work for Do CONCURRENT
5. make work for gfortran coarrays (OpenMP)
6. make work for ifx coarrays (MPI)
7. make seed for OpenMP/MPI available as input from the user
