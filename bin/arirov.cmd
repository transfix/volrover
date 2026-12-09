@echo off
rem arirov.cmd: run arirov, VolumeRover as an Ariadne application, in a stock Ariadne host, on
rem Windows.
rem
rem   arirov [--python] [--terminal] [--dry-run] [host flags...] [-- doc args...]
rem
rem As bin/arirov does elsewhere: `arigl run` on share\arirov\main.ari, in a window; --python runs
rem it in ariglx (arigl with Python, which adds the Python console); --terminal draws it in the
rem console (`arigl run --terminal`).
rem
rem Other options go to the host before the document; arguments after -- go to the document.
rem The documents are in <prefix>\share\arirov, <prefix> being this script's directory's parent.
rem arigl and ariglx come from <prefix>\bin, else PATH; ARIROV_ARIGL names another.
setlocal EnableExtensions DisableDelayedExpansion

set "ME=arirov"
for %%I in ("%~dp0..") do set "PREFIX=%%~fI"
set "SHARE=%PREFIX%\share\arirov"
if not exist "%SHARE%\main.ari" (
  echo %ME%: arirov's documents are not in %SHARE% 1>&2
  exit /b 2
)

set "PYTHON="
set "MODE="
set "DRYRUN="
set "HOSTARGS="
set "DOCARGS="

:parse
if "%~1"=="" goto parsed
if "%~1"=="--" goto docargs
if /i "%~1"=="--python" (
  set "PYTHON=1"
  shift
  goto parse
)
if /i "%~1"=="--terminal" (
  set "MODE= --terminal"
  shift
  goto parse
)
if /i "%~1"=="--dry-run" (
  set "DRYRUN=1"
  shift
  goto parse
)
if /i "%~1"=="-h" goto usage
if /i "%~1"=="--help" goto usage
set HOSTARGS=%HOSTARGS% %1
shift
goto parse

:docargs
shift
:docargs_loop
if "%~1"=="" goto parsed
set DOCARGS=%DOCARGS% %1
shift
goto docargs_loop

:parsed
set "NAME=arigl"
if defined PYTHON set "NAME=ariglx"
set "HOST="
if defined ARIROV_ARIGL (
  if not exist "%ARIROV_ARIGL%" (
    echo %ME%: ARIROV_ARIGL names %ARIROV_ARIGL%, which is not a program 1>&2
    exit /b 2
  )
  set "HOST=%ARIROV_ARIGL%"
  goto have_host
)
if exist "%PREFIX%\bin\%NAME%.exe" (
  set "HOST=%PREFIX%\bin\%NAME%.exe"
  goto have_host
)
for %%P in (%NAME%.exe) do set "HOST=%%~$PATH:P"
if not defined HOST (
  echo %ME%: %NAME% is not installed: looked in %PREFIX%\bin and on PATH ^(cvcpkg install %NAME%^) 1>&2
  exit /b 2
)
:have_host

set CMDLINE="%HOST%" run%MODE%%HOSTARGS% "%SHARE%\main.ari"%DOCARGS%

if defined DRYRUN (
  echo(%CMDLINE%
  exit /b 0
)
%CMDLINE%
exit /b %ERRORLEVEL%

:usage
echo usage: %ME% [--python] [--terminal] [--dry-run] [host flags...] [-- doc args...]
echo.
echo   --python     run in ariglx (arigl with Python): the Python console too
echo   --terminal   draw in the console (arigl run --terminal)
echo   --dry-run    print the host command instead of running it
echo   -h, --help   this help
echo.
echo Other options go to the host (arigl or ariglx) before the document. Arguments
echo after -- go to the document.
exit /b 0
