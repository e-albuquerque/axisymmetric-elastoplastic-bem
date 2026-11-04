@echo off
REM ============================================================================
REM Build script for Axisymmetric Elastoplastic BEM (MSYS2 / MinGW-w64 UCRT64)
REM ============================================================================

if exist "C:\msys64\ucrt64\bin" (
    set "PATH=C:\msys64\ucrt64\bin;%PATH%"
)

echo Compiling Axisymmetric Elastoplastic BEM...
gfortran -fopenmp -O3 -fdefault-real-8 -Wall -Wextra -static ^
    data_mod.f90 io_mod.f90 solver_mod.f90 assembly_mod.f90 main.f90 ^
    -o bem_axis_ep.exe -llapack -lblas

if %ERRORLEVEL% EQU 0 (
    echo Build successful: bem_axis_ep.exe
) else (
    echo Build failed with error code %ERRORLEVEL%.
    exit /b %ERRORLEVEL%
)
