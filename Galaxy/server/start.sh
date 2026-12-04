#!/usr/bin/env bash
set -euo pipefail

code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo_dir="$(dirname "$code_dir")"
deployment="${MINISCOPE_GALAXY_HOME:-$HOME/.local/share/miniscope-galaxy}"
state="$deployment/state"
runtime="$deployment/runtime"
umask 077
mkdir -p "$state"/{cache,tool-data,files,jobs}

exec 9>"$state/server.lock"
flock -n 9 || exit 0

exec bwrap --unshare-user --unshare-pid --unshare-ipc --cap-drop ALL \
  --ro-bind "$runtime" / \
  --bind "$state" /state \
  --tmpfs /miniscope/pipeline \
  --ro-bind "$code_dir" /miniscope/pipeline/galaxy \
  --ro-bind "$repo_dir/pipeline/resumir_ensembles.py" /miniscope/pipeline/resumir_ensembles.py \
  --ro-bind /etc/resolv.conf /etc/resolv.conf \
  --dev /dev --proc /proc --tmpfs /tmp --chdir /galaxy \
  /usr/bin/env -i HOME=/state USER=miniscope LOGNAME=miniscope LANG=C.UTF-8 \
  PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 \
  PATH=/galaxy_venv/bin:/tool_deps/_conda/bin:/usr/bin:/bin \
  GALAXY_ROOT_DIR=/galaxy GALAXY_CONFIG_FILE=/state/galaxy.yml \
  /galaxy_venv/bin/uvicorn --app-dir /galaxy/lib --host "${MINISCOPE_HOST:-127.0.0.1}" --port 17809 \
  --factory galaxy.webapps.galaxy.fast_factory:factory
