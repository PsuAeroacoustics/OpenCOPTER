@echo off
rem Native Windows build of OpenCOPTER and wopwopd (without VTK support).
rem
rem Usage: build_windows.bat [native^|generic-avx^|generic-avx2] [release^|debug]
rem
rem Run from an activated environment made with environment_windows.yml.
rem Visual Studio with the "Desktop development with C++" workload is required.
setlocal

set "CPU=%~1"
if not defined CPU set "CPU=native"
set "MODE=%~2"
if not defined MODE set "MODE=release"

if /i not "%CPU%"=="native" if /i not "%CPU%"=="generic-avx" if /i not "%CPU%"=="generic-avx2" goto usage
if /i not "%MODE%"=="release" if /i not "%MODE%"=="debug" goto usage
if /i "%MODE%"=="debug" if /i not "%CPU%"=="native" (
    echo Debug builds only support the native CPU target. 1>&2
    exit /b 1
)

if not defined CONDA_PREFIX goto noenv
where ldc2 >nul 2>nul || goto noenv
where dub >nul 2>nul || goto noenv

set "CONFIG=%MODE%-%CPU%"
echo Building OpenCOPTER with build configuration %CONFIG%

cd /d "%~dp0"
dub build -c library-python312-novtk -b %CONFIG% --compiler=ldc2 || exit /b 1

cd oc_fly\dependencies\wopwopd
dub build -c library-python312 -b %CONFIG% --compiler=ldc2 || exit /b 1
exit /b 0

:noenv
echo Activate the opencopter environment first: 1>&2
echo   conda env create -f environment_windows.yml 1>&2
echo   conda activate opencopter 1>&2
exit /b 1

:usage
echo Usage: build_windows.bat [native^|generic-avx^|generic-avx2] [release^|debug] 1>&2
exit /b 1
