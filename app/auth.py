"""Optional shared-password gate; no passwords stored in browser or files."""
import hashlib
import hmac
import os


def password_fingerprint(password):
    """Use a digest only as a server-session marker, never as an exported token."""
    return hashlib.sha256(password.encode('utf-8')).hexdigest()


def passwords_match(candidate, expected):
    """Compare fixed-size UTF-8 password digests in constant time."""
    return hmac.compare_digest(password_fingerprint(candidate), password_fingerprint(expected))


def configured_password(st):
    """Environment wins over Streamlit secrets; an absent secret is optional."""
    environment = os.environ.get('APP_PASSWORD')
    if environment is not None:
        return environment
    try:
        return str(st.secrets.get('APP_PASSWORD', ''))
    except FileNotFoundError:
        return ''


def require_access(st):
    """Return access status before rendering upload widgets or private results."""
    password = configured_password(st)
    if not password:
        return True
    fingerprint = password_fingerprint(password)
    if st.session_state.get('_authenticated_for') == fingerprint:
        if st.sidebar.button('Cerrar sesión'):
            # Remove private geometry, upload widgets, downloads and cache marker.
            st.session_state.clear()
            st.rerun()
        return True
    st.subheader('Acceso a la aplicación')
    with st.form('login'):
        candidate = st.text_input('Contraseña', type='password', key='_login_password')
        submitted = st.form_submit_button('Entrar')
    if submitted:
        if passwords_match(candidate, password):
            st.session_state['_authenticated_for'] = fingerprint
            st.session_state.pop('_login_password', None)
            st.rerun()
        else:
            st.error('Contraseña incorrecta.')
    return False
