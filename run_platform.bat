@echo off
setlocal
cd /d "%~dp0" || exit /b 1

if exist ".venv-app\Scripts\python.exe" (
    ".venv-app\Scripts\python.exe" scripts\launch.py %*
    goto :finished
)
for %%V in (3.11 3.12 3.13 3.10 3) do (
    py -%%V -c "import sys; sys.exit(sys.version_info < (3, 10))" >nul 2>&1
    if not errorlevel 1 (
        py -%%V scripts\launch.py %*
        goto :finished
    )
)
python -c "import sys; sys.exit(sys.version_info < (3, 10))" >nul 2>&1
if errorlevel 1 (
    echo Install Python 3.11 from python.org, then open this launcher again.
    pause
    exit /b 1
)
python scripts\launch.py %*

:finished
set "launch_status=%errorlevel%"
if not "%launch_status%"=="0" pause
exit /b %launch_status%
