# Description

This project will

- integrate a function of 1 dimension or an X/Y data table using these methods:

 1. Rectangular (left bin boundary)
 2. Rectangular (right bin boundary)
 3. Trapezoid
 4. Cubic Hermit
 5. Simpson's 1/3 rule
 6. Simpson's 3/8 rule
 7. Piece-wise Gauss (can only be used with a function but needs X-values to define the subintervals) at 2 points/subinterval
 8. Piece-wise Gauss (can only be used with a function but needs X-values to define the subintervals) at 10 points/subinterval
 9. Gauss (can only be used with a function)
10. Monte Carlo (can only be used with a function and is reproducible across runs)
11. Richardson Extrapolation (Romberg Integration) of 1D methods 1 through 9 (minus 6 as that need mod(N,3) instead of 2^N)

- integrate a function of multiple dimensions using these methods:

1. Monte Carlo (reproducible across runs - except for Do Concurrent with multiple cores - not sure why!?!)

Abstrasct interfaces are used to define the functions created by the user and those interfaces are defined in this project.  The 1D interface uses a x value to get a f(x) value.  The multi-dimension (MD) interface uses an array x values, of dimension d, where the array index represents the dimension of the independent variable, to get the f(x(1:d)) value.

# Objects Created

## Objectes created
- Integration_Data

## Abstract interfaces created
- Integration_Function_1D
- Integration_Function_MD

## Public functions
- Integrate ( Func )
   * Func   - Procedure,ptr: a procedure pointer that is of type Integration_Function_1D for a 1D integration
   * Result - rkind: the integral value
- Integrate ( Func, Dimen )
   * Func   - Procedure,ptr: a procedure pointer that is of type Integration_Function_MD for a multi-dimensional integration
   * Dimen  - ikind: the dimension of the function being integrated
   * Result - rkind: the integral value
- Integrate ( X, Y )
   * X      - rkind, alloc, dimen(:): the X data to integrate over.  For the X/Y data table, the values should be [A,B] and there should be N elements in the array.
   * Y      - rkind, alloc, dimen(:): The same as X only for the Y values
   * Result - rkind: the integral value
- Integrate ( Func, tol )
   * Func   - Procedure,ptr: a procedure pointer that is of type Integration_Function_1D for a 1D integration
   * tol    - rkind: the tolerance used to stop the Richardson Extrapolation (Romberg Integration)
   * Result - rkind: the integral value

## Public pure functions
- get_Error()
   * Result - logical: get the error flag for set_ABN and set_Method
- get_Rectangular_Left()
   * Result - ikind: the integration method for Rectangular Left
- get_Rectangular_Right()
   * Result - ikind: the integration method for Rectangular Right
- get_Trapezoid()
   * Result - ikind: the integration method for Trapezoid
- get_Cubic_Hermit()
   * Result - ikind: the integration method for Cubic Hermit
- get_Simpsons_One_Third()
   * Result - ikind: the integration method for 1/3 Simpons rule
- get_Simpsons_Three_Eighths()
   * Result - ikind: the integration method for 3/8 Simpons rule
- get_Piecewise_Gauss_2()
   * Result - ikind: the integration method for Piecewise Guass with 2-points per subinterval
- get_Piecewise_Gauss_10()
   * Result - ikind: the integration method for Piecewise Guass with 10-points per subinterval
- get_Gauss()
   * Result - ikind: the integration method for Guass
- get_Monte_Carlo()
   * Result - ikind: the integration method for Monte Carlo
- get_Romberg_Converged()
   * Result - logical: a flag to determine if the Romberg Integration converged to the tolerance passed
- get_Romberg_Tolerance()
   * Result - rkind: gets the actual tolerance of the Romberg integration
- get_Romberg_N()
   * Result - ikind: get the number of intervals used to get the converged answer
- Convert_Method_2_Name ( Method )
   * Method - ikind: the method (one of the get_[methods])
   * Result - char: The user readable name, character string, of the method
- get_First_Method()
   * Result - ikind: The identifier of the first method in the list from the other get_[methods]
- get_Last_Method()
   * Result - ikind: The identifier of the last method in the list from the other get_[methods]
- get_First_Table_Method()
   * Result - ikind: The identifier of the first method in the list from the other get_[methods] that can use a table
- get_Last_Table_Method()
   * Result - ikind: The identifier of the last method in the list from the other get_[methods] that can use a table
- get_First_Function_Method()
   * Result - ikind: The identifier of the first method in the list from the other get_[methods] that can use a function
- get_Last_Function_Method()
   * Result - ikind: The identifier of the last method in the list from the other get_[methods] that can use a function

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
!
! Integrate Pi_Func(x) => 4/(1+x^2) from A to B with a value of 4.0_srkind*atan(1.0_srkind)
!
F1 => Pi_Func
Call ID%set_ABN ( A, B, N )
Call ID%set_Method ( ID%get_Trapezoid() )
ans = ID%Integrate ( F1 )
!
! Create the X(N) and Y(N) data tables from F1 necessary to integrate Pi_Func(x) => 4/(1+x^2) from A to B with a value of 4.0_srkind*atan(1.0_srkind)
!
Call ID%set_ABN ( A, B, N )
Call ID%set_Method ( ID%get_Trapezoid() )
ans = ID%Integrate ( X, Y )
!
! The answer to this function is 8/3.
!
D = 2
Allocate ( A_MD(D), source=[-1.0_rkind,-2.0_rkind] )
Allocate ( B_MD(D), source=[+1.0_rkind,+2.0_rkind] )
Samples = 1000000_ikind
Call ID%set_ABN ( A_MD, B_MD, Samples )
Call ID%set_Method ( ID%get_Monte_Carlo() )
FM => MD_Func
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

The fastest method to calcualte pi is the Piecewise 2-point per subinterval Gauss method.  It has a tolerance to calculate pi of 9.0e-9.  The most accurate method for the function are the Piecewise 10-point per subinterval Gauss method and the 2 and 10-point per subinterval Gauss method with Richardson Expansion (Romberg Integration) giving an exact answer (0.0e+0 tolerance).

# Called Objects

- kind_parameters_mod
- random_number_data_mod

# Testing

A MathCAD sheet was used to work out the Gauss and Piecewise Gauss method along with the Monte Carlo 2D and 6D function.  All the rest of the results are a known value (pi = 4.0_srkind * atan(1.0_srkind))

# Left to do

1. 2D and 3D Func and X/Y table data for each and other methods
2. Interpolate the X/Y table data, up to 3D, for all methods (minus Romberg)
3. Make gauleg a pure subroutine/function/module so it can be moved into the Gauss integration function (which is pure)
4. make work for coarrays (OpenMP/OpenMPI)
5. make seed available as input from the user
6. Find out why Do Concuurent is not reproducible
7. Integrate a cubic spline with function and tables
