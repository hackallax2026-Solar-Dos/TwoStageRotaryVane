# Software

Simulation code for the two-stage rotary vane air motor. Everything here produces **simulated** results. Run commands from this `software/` folder, so the paths in the docs match.

| Folder | What it is | Start here |
|---|---|---|
| `src/air-motor-sim/` | Lumped model of tank, hose, engine, generator and load for the 30 s run. Design sweeps (port timing, vane count, size, leak gap) and their results | [docs/air-motor-design.md](docs/air-motor-design.md) |
| `src/openfoam/` | OpenFOAM 11 in Docker: `of.sh` wrapper and `validate.sh` smoke test | [docs/openfoam-setup.md](docs/openfoam-setup.md) |
| `src/openfoam/vane/` | 2D moving-mesh CFD model of one vane stage. Compares CFD with the lumped estimate at the same operating point | [docs/openfoam-vane-cfd.md](docs/openfoam-vane-cfd.md) |
| `src/openfoam/compact-vane/` | 3D frozen-rotor CFD starter cases for the compact 22.5/54 cc design | [src/openfoam/compact-vane/README.md](src/openfoam/compact-vane/README.md) |
| `data/` | Modelled 30 s hose pressure and flow curves | [docs/dyno-matching.md](docs/dyno-matching.md) |
| `docs/` | Design study, generator and load matching, CFD usage and results, hose test | |

## Requirements
- Lumped model: Python 3 with numpy and matplotlib.
- CFD: Docker and the `openfoam/openfoam11-paraview510` image, run from Linux or WSL2. See `docs/openfoam-setup.md`.

## Quick start
```sh
cd software
python3 src/air-motor-sim/size_sweep.py                    # lumped-model size sweep
./src/openfoam/validate.sh                                 # OpenFOAM smoke test
python3 src/openfoam/vane/vanecfd.py run hp1 --preset hp   # one CFD case (45 to 90 minutes)
python3 src/openfoam/vane/vanecfd.py status
python3 src/openfoam/vane/vanecfd.py post hp1
```

## Where this came from
Copied on 2026-12-06 from the team workspace repository `hackallax2026-Solar-Dos/agent_workspace`:

| Content | Source branch | Commit |
|---|---|---|
| `src/air-motor-sim/`, `docs/air-motor-design.md`, `docs/tests/` | `advait/docs/air-motor-design` | 95e0093 |
| `src/openfoam/compact-vane/`, `docs/dyno-matching.md`, `docs/diagrams/`, `data/` | `parthiv/research/dyno-matching` | 3e9498e |
| `src/openfoam/of.sh`, `validate.sh`, `src/openfoam/vane/`, `docs/openfoam-*.md` | `parthiv/feat/openfoam-setup` | 45a2b28 |

Some links inside the docs point to files that stayed in the workspace repository.
