# Repository-root context. HF Spaces Docker SDK, Render, Fly.io and Cloud Run.
FROM python:3.13-slim-bookworm
ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1 \
    PORT=7860 \
    HOME=/home/app \
    STREAMLIT_BROWSER_GATHER_USAGE_STATS=false
RUN apt-get update && apt-get install -y --no-install-recommends \
    libgl1 libegl1 libglib2.0-0 libxrender1 libxext6 libsm6 libgomp1 \
    && rm -rf /var/lib/apt/lists/* \
    && useradd --create-home --uid 1000 app
WORKDIR /opt/glass
COPY app/requirements.txt app/requirements-cad.txt /tmp/requirements/
RUN python -m pip install -r /tmp/requirements/requirements.txt -r /tmp/requirements/requirements-cad.txt
# Copy only runtime sources; never company uploads, local outputs, or credentials.
COPY --chown=app:app reconstruction.py reconstruction_to_stl.py measurements_to_rays.py demo.py plots.py ./
COPY --chown=app:app app/ ./app/
COPY --chown=app:app .streamlit/config.toml ./.streamlit/config.toml
USER app
EXPOSE 7860
HEALTHCHECK --interval=30s --timeout=5s --start-period=60s --retries=3 \
    CMD python -c "import os,urllib.request; urllib.request.urlopen('http://127.0.0.1:'+os.environ.get('PORT','7860')+'/_stcore/health',timeout=4)"
CMD ["python", "-m", "app.launch"]
