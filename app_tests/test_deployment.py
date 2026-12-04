"""Password gate, launcher portability and deployment artifact contracts."""
from pathlib import Path
from unittest.mock import patch

import pytest
from streamlit.testing.v1 import AppTest

from app.auth import passwords_match
from app.launch import server_command
from app_tests.test_app import button, control

ROOT = Path(__file__).resolve().parents[1]


def test_password_comparison_handles_unicode_and_wrong_values():
    assert passwords_match('óptica-123', 'óptica-123')
    assert not passwords_match('optica-123', 'óptica-123')
    assert not passwords_match('', 'óptica-123')


def test_gate_blocks_uploads_accepts_password_and_logs_out(monkeypatch):
    monkeypatch.setenv('APP_PASSWORD', 'synthetic-test-password')
    app = AppTest.from_file(ROOT/'app/main.py', default_timeout=30).run()
    assert not app.exception
    assert not app.radio
    control(app.text_input, 'Contraseña').set_value('wrong')
    button(app, 'Entrar').click().run()
    assert any('Contraseña incorrecta' in error.value for error in app.error)
    assert not app.radio
    control(app.text_input, 'Contraseña').set_value('synthetic-test-password')
    button(app, 'Entrar').click().run()
    assert not app.exception
    assert app.radio
    assert '_login_password' not in app.session_state
    button(app, 'Cargar ejemplo sintético').click().run()
    assert 'input_data' in app.session_state
    button(app, 'Cerrar sesión').click().run()
    assert not app.exception
    assert 'input_data' not in app.session_state
    assert not app.radio


def test_password_rotation_revokes_an_existing_session(monkeypatch):
    monkeypatch.setenv('APP_PASSWORD', 'old-password')
    app = AppTest.from_file(ROOT/'app/main.py', default_timeout=30).run()
    control(app.text_input, 'Contraseña').set_value('old-password')
    button(app, 'Entrar').click().run()
    assert app.radio
    monkeypatch.setenv('APP_PASSWORD', 'new-password')
    app.run()
    assert not app.radio
    assert app.text_input


def test_launcher_and_docker_contract():
    assert '--server.port=7860' in server_command({})
    assert '--server.port=8080' in server_command({'PORT': '8080'})
    for bad in ['abc', '0', '65536']:
        with pytest.raises(ValueError):
            server_command({'PORT': bad})
    docker = (ROOT/'Dockerfile').read_text()
    assert 'requirements-cad.txt' in docker
    assert 'USER app' in docker and 'EXPOSE 7860' in docker
    assert 'app.launch' in docker and '/_stcore/health' in docker
    assert 'COPY . ' not in docker
    ignore = (ROOT/'.dockerignore').read_text()
    assert 'output' in ignore and 'secrets.toml' in ignore and '.venv' in ignore
