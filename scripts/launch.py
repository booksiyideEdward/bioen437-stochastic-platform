"""Create the local app environment on first use, then start Streamlit."""

import hashlib
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
VENV = ROOT / ".venv-app"
PYTHON = VENV / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def main():
    os.chdir(ROOT)
    cache = ROOT / ".cache"
    for variable, folder in {"XDG_CACHE_HOME": cache, "PIP_CACHE_DIR": cache / "pip",
                             "MPLCONFIGDIR": cache / "mpl", "TMPDIR": cache / "tmp",
                             "TEMP": cache / "tmp", "TMP": cache / "tmp"}.items():
        folder.mkdir(parents=True, exist_ok=True)
        os.environ[variable] = str(folder)
    os.environ["PIP_DISABLE_PIP_VERSION_CHECK"] = "1"

    if not PYTHON.is_file():
        print("Setting up the platform's Python environment…", flush=True)
        subprocess.run([sys.executable, "-m", "venv", str(VENV)], check=True)

    # Mark a successful install so interrupted downloads retry on the next launch.
    requirements = ROOT / "requirements.txt"
    digest = hashlib.sha256(requirements.read_bytes()).hexdigest()
    marker = VENV / ".requirements-sha256"
    if not marker.is_file() or marker.read_text(encoding="utf-8") != digest:
        print("Installing the simulation and plotting tools. This requires internet access.", flush=True)
        if subprocess.run([str(PYTHON), "-m", "pip", "--version"], capture_output=True).returncode:
            subprocess.run([str(PYTHON), "-m", "ensurepip", "--upgrade"], check=True)
        subprocess.run([str(PYTHON), "-m", "pip", "install", "-r", str(requirements)], check=True)
        marker.write_text(digest, encoding="utf-8")

    print("Starting the platform. To close it, press Ctrl+C in this window.", flush=True)
    command = [str(PYTHON), "-m", "streamlit", "run", "app.py", *sys.argv[1:]]
    if os.name == "nt":
        return subprocess.call(command)
    os.execv(command[0], command)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Setup failed ({exc}). Check your connection and Python installation, then reopen the launcher.")
    except KeyboardInterrupt:
        sys.exit(0)
