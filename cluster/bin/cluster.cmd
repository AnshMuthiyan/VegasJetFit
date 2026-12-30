@echo off
setlocal
set "CLUSTER_ROOT=%~dp0.."
for %%I in ("%CLUSTER_ROOT%") do set "CLUSTER_ROOT=%%~fI"

set "PY_CMD="
if exist "%CLUSTER_ROOT%\..\..\..\.venv\Scripts\python.exe" (
    "%CLUSTER_ROOT%\..\..\..\.venv\Scripts\python.exe" -c "import sys; sys.exit(sys.version_info < (3, 11))" >nul 2>&1
    if not errorlevel 1 set "PY_CMD=%CLUSTER_ROOT%\..\..\..\.venv\Scripts\python.exe"
)
if not defined PY_CMD if exist "%CLUSTER_ROOT%\..\..\.venv\Scripts\python.exe" (
    "%CLUSTER_ROOT%\..\..\.venv\Scripts\python.exe" -c "import sys; sys.exit(sys.version_info < (3, 11))" >nul 2>&1
    if not errorlevel 1 set "PY_CMD=%CLUSTER_ROOT%\..\..\.venv\Scripts\python.exe"
)
if not defined PY_CMD (
    where python >nul 2>&1 && python -c "import sys; sys.exit(sys.version_info < (3, 11))" >nul 2>&1
    if not errorlevel 1 set "PY_CMD=python"
)
if not defined PY_CMD (
    where py >nul 2>&1 && py -3 -c "import sys; sys.exit(sys.version_info < (3, 11))" >nul 2>&1
    if not errorlevel 1 (
        if defined PYTHONPATH (
            set "PYTHONPATH=%CLUSTER_ROOT%;%PYTHONPATH%"
        ) else (
            set "PYTHONPATH=%CLUSTER_ROOT%"
        )
        py -3 -m slurmkit %*
        exit /b %ERRORLEVEL%
    )
)
if not defined PY_CMD (
    echo cluster: Python ^>= 3.11 not found. Activate your venv or install Python 3.11+. 1>&2
    exit /b 1
)

if defined PYTHONPATH (
    set "PYTHONPATH=%CLUSTER_ROOT%;%PYTHONPATH%"
) else (
    set "PYTHONPATH=%CLUSTER_ROOT%"
)
"%PY_CMD%" -m slurmkit %*
exit /b %ERRORLEVEL%
