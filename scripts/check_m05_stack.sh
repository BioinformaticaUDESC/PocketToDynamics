#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
exec "${P2D_PYTHON:-python}" scripts/05_engine_preflight.py
