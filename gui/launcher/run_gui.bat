@echo off
REM Auralis Studio - Windows Launcher
REM Starts the Auralis GUI server and opens the browser

setlocal

REM Get the directory of this script (gui\launcher) and the repo root (two levels up)
set "SCRIPT_DIR=%~dp0"
set "REPO_ROOT=%SCRIPT_DIR%..\.."

REM Check for Python
python --version >nul 2>&1
if errorlevel 1 (
    echo Error: Python is not installed or not in PATH.
    echo Please install Python 3.9 or later from https://www.python.org/
    pause
    exit /b 1
)

REM Check if auralis is installed
python -c "import auralis" >nul 2>&1
if errorlevel 1 (
    echo Auralis is not installed. Installing from %REPO_ROOT% ...
    python -m pip install -e "%REPO_ROOT%"
    if errorlevel 1 (
        echo Failed to install Auralis.
        pause
        exit /b 1
    )
)

REM Check if FastAPI/uvicorn are installed
python -c "import fastapi, uvicorn" >nul 2>&1
if errorlevel 1 (
    echo Installing GUI dependencies...
    python -m pip install -r "%REPO_ROOT%\gui\requirements.txt"
    if errorlevel 1 (
        echo Failed to install dependencies.
        pause
        exit /b 1
    )
)

REM Start the server
cd /d "%REPO_ROOT%"
python -m gui

pause
