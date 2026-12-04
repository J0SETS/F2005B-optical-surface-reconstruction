"""Real HTTP startup smoke test; no browser, external network or persistent data."""
import os
from pathlib import Path
import socket
import subprocess
import time
from urllib.error import URLError
from urllib.request import urlopen

from app.launch import server_command

ROOT = Path(__file__).resolve().parents[1]


def test_server_starts_on_assigned_port_and_reports_health():
    """Use the same command as Docker, then cleanly remove the child process."""
    with socket.socket() as listener:
        listener.bind(('127.0.0.1', 0))
        port = listener.getsockname()[1]
    environment = {**os.environ, 'PORT': str(port)}
    flags = subprocess.CREATE_NO_WINDOW if os.name == 'nt' else 0
    process = subprocess.Popen(server_command(environment), cwd=ROOT, env=environment,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, creationflags=flags)
    try:
        deadline = time.monotonic()+25
        healthy = False
        while time.monotonic() < deadline:
            if process.poll() is not None:
                raise AssertionError(f'Streamlit terminated during startup: {process.returncode}')
            try:
                with urlopen(f'http://127.0.0.1:{port}/_stcore/health', timeout=1) as response:
                    healthy = response.status == 200 and response.read() == b'ok'
                if healthy:
                    break
            except (URLError, OSError):
                time.sleep(.1)
        assert healthy, 'Streamlit did not report healthy within 25 seconds.'
        with urlopen(f'http://127.0.0.1:{port}/', timeout=2) as response:
            assert response.status == 200
            assert b'<html' in response.read().lower()
    finally:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait(timeout=5)
