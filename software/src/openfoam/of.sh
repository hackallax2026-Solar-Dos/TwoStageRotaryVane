#!/usr/bin/env bash
# Run an OpenFOAM 11 command in Docker. Usage (from WSL/Linux): src/openfoam/of.sh <case-dir-parent> <command...>
# Example: src/openfoam/of.sh src/openfoam/cases "cd pitzDaily && blockMesh && simpleFoam"
set -euo pipefail
dir="$(cd "$1" && pwd)"; shift
exec docker run --rm -u "$(id -u):$(id -g)" -v "$dir":/work -w /work \
  --entrypoint bash openfoam/openfoam11-paraview510 -c "source /opt/openfoam11/etc/bashrc && $*"
