# OpenFOAM setup

OpenFOAM runs in Docker (image `openfoam/openfoam11-paraview510`, OpenFOAM Foundation v11). No root install is needed. Docker must be usable from your shell, e.g. WSL2 Ubuntu with your user in the `docker` group.

## Setup
```sh
docker pull openfoam/openfoam11-paraview510
src/openfoam/validate.sh      # smoke test: pitzDaily, ~40 s, ends with "End"
```

## Run your own case
```sh
src/openfoam/of.sh path/to/cases "cd myCase && blockMesh && foamRun -solver incompressibleFluid"
```
`of.sh <dir> <cmd>` mounts `<dir>` at `/work` and runs `<cmd>` with OpenFOAM sourced as your user.

## Gotchas
- The image entrypoint is an interactive banner shell; the scripts override it with `--entrypoint bash`.
- `$FOAM_TUTORIALS` is not set in the container; tutorials are in `/opt/openfoam11/tutorials`.
- v11 uses `foamRun -solver <name>`; `simpleFoam` is a wrapper. The pitzDaily `blockMeshDict` is in `tutorials/resources/blockMesh/pitzDaily`.
- On Windows, run from WSL; docker was not on the Windows PATH.

## Status
Verified 2026-12-05: pitzDaily completes. No turbine/air-motor CFD case exists yet.
