#!/usr/bin/env bash
# Launch miRScope with the project's virtual environment.
# Usage: ./run.sh                        (http://localhost:8501)
#        ./run.sh --server.port 8502
set -euo pipefail
cd "$(dirname "$0")"
exec ./.venv-1/bin/python -m streamlit run app.py "$@"
