#!/usr/bin/env bash
# Run a command inside the OpenFOAM 11 container.
#   /work   = this folder (scripts, vaneMotion source, build/)
#   /cases  = case directory root: $VANE_CASES, default ~/vane-cfd-cases
#             (kept on the Linux filesystem; /mnt/c is very slow for OpenFOAM I/O)
# Usage (WSL/Linux): src/openfoam/vane/dk.sh "<command>"
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
cases="${VANE_CASES:-$HOME/vane-cfd-cases}"
mkdir -p "$cases" "$here/build"
exec docker run --rm -u "$(id -u):$(id -g)" -v "$here":/work -v "$cases":/cases -w /cases \
  -e HOME=/tmp --entrypoint bash "${VANE_OF_IMAGE:-openfoam/openfoam11-paraview510}" -c \
  "source /opt/openfoam11/etc/bashrc; export FOAM_USER_LIBBIN=/work/build LD_LIBRARY_PATH=/work/build:\$LD_LIBRARY_PATH; $*"
