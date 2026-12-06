#!/usr/bin/env bash
# Smoke test: tutorial pitzDaily (simpleFoam) in a scratch dir outside the repo.
set -euo pipefail
repo="$(cd "$(dirname "$0")/../.." && pwd)"
scratch="$(mktemp -d)"
docker run --rm -u "$(id -u):$(id -g)" -v "$scratch":/work -w /work --entrypoint bash openfoam/openfoam11-paraview510 -c \
 'source /opt/openfoam11/etc/bashrc && cp -r /opt/openfoam11/tutorials/incompressibleFluid/pitzDaily . && cd pitzDaily && blockMesh -dict /opt/openfoam11/tutorials/resources/blockMesh/pitzDaily >/dev/null && foamRun -solver incompressibleFluid 2>&1 | tail -5'
rm -rf "$scratch"
