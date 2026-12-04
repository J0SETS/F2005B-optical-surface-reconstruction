"""Portable container launcher: honor PORT without shell interpolation."""
import os
import sys


def server_command(environment=None):
    """Return a Streamlit command with a validated port; no interactive windows."""
    environment = os.environ if environment is None else environment
    port = int(environment.get('PORT', '7860'))
    if not 1 <= port <= 65535:
        raise ValueError('PORT must be between 1 and 65535.')
    return [sys.executable, '-m', 'streamlit', 'run', 'app/main.py',
            '--server.address=0.0.0.0', f'--server.port={port}', '--server.headless=true',
            '--browser.gatherUsageStats=false', '--server.maxUploadSize=100',
            '--server.enableXsrfProtection=true']


if __name__ == '__main__':
    command = server_command()
    os.execv(sys.executable, command)
