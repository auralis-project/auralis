#!/usr/bin/env bash
# Auralis Studio - Linux/macOS Launcher

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$(dirname "$SCRIPT_DIR")")"

# Check for Python
if ! command -v python3 &> /dev/null; then
    echo "Error: Python 3 is not installed."
    exit 1
fi

# Check if auralis is installed
if ! python3 -c "import auralis" &> /dev/null; then
    echo "Auralis is not installed. Installing from $REPO_ROOT ..."
    python3 -m pip install -e "$REPO_ROOT"
fi

# Check if FastAPI/uvicorn are installed
if ! python3 -c "import fastapi, uvicorn" &> /dev/null; then
    echo "Installing GUI dependencies..."
    python3 -m pip install -r "$REPO_ROOT/gui/requirements.txt"
fi

# Start the server
cd "$REPO_ROOT"
python3 -m gui
