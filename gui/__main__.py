# -*- coding: utf-8 -*-
"""Entry point for the Auralis GUI server."""
import os
import sys
import webbrowser
import threading
import time
from pathlib import Path

# Add the repo root to the path
_ROOT = Path(__file__).resolve().parent.parent.parent
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))


def main():
    import uvicorn
    from gui.backend.main import app

    host = os.environ.get("AURALIS_GUI_HOST", "127.0.0.1")
    port = int(os.environ.get("AURALIS_GUI_PORT", "8000"))
    no_browser = os.environ.get("AURALIS_GUI_NO_BROWSER", "") == "1"

    url = f"http://{host}:{port}"
    print(f"Auralis Studio starting at {url}")
    print("Press Ctrl+C to stop")

    if not no_browser:
        def open_browser():
            time.sleep(1.5)
            webbrowser.open(url)
        threading.Thread(target=open_browser, daemon=True).start()

    uvicorn.run(app, host=host, port=port, log_level="info")


if __name__ == "__main__":
    main()
