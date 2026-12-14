#!/usr/bin/env bash
# Run a repository script inside the WSL mecha env (openalea.mecha).
set -e
ENV="$HOME/miniforge3/envs/mecha"
export PATH="$ENV/bin:$PATH"
cd "$(dirname "$0")/../.."
exec python -u "$@"
