#!/usr/bin/env bash
# Run a repository script inside the WSL fracvac_env (FEniCS legacy + bvpy).
# Usage (from Windows Git Bash):
#   MSYS_NO_PATHCONV=1 wsl -d Ubuntu -- bash src/wsl/run_fenics.sh src/<script>.py [args]
set -e
ENV="$HOME/miniforge3/envs/fracvac_env"
export PATH="$ENV/bin:$PATH"
export PKG_CONFIG_PATH="$ENV/lib/pkgconfig:$PKG_CONFIG_PATH"
cd "$(dirname "$0")/../.."
exec python -u "$@"
