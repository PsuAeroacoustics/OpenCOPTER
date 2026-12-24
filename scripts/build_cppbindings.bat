@echo off
rem Windows counterpart of build_cppbindings.sh: builds the C++ bindings object
rem that dub links into libopencopter. Must fail loudly, otherwise dub would
rem link a stale object.
setlocal

cd /d "%~dp0.."

rem Ninja needs the MSVC environment. Load it if the caller has not done so.
where cl >nul 2>nul
if not errorlevel 1 goto have_cl
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%VSWHERE%" (
    echo Visual Studio with the C++ workload is required to build OpenCOPTER 1>&2
    exit /b 1
)
set "VSROOT="
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSROOT=%%i"
if not defined VSROOT (
    echo No Visual Studio installation with the C++ x64 tools was found 1>&2
    exit /b 1
)
call "%VSROOT%\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
:have_cl

if not defined DUB_BUILD_TYPE set "DUB_BUILD_TYPE=release"

cmake . -DBUILD_TYPE="%DUB_BUILD_TYPE%" -B build -G Ninja -DCMAKE_CXX_COMPILER=cl
if errorlevel 1 exit /b 1
cmake --build build
if errorlevel 1 exit /b 1
