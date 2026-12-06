# OpenFOAM model of the sliding-vane air motor (v1)

## 1. What this is
A 2D model of ONE stage of the vane motor, solved with OpenFOAM 11. The stage is a slab with the real axial length, so torque, power and mass flow come out in real units.

It runs at a FIXED operating point: inlet pressure, back pressure and rpm. The result is compared with the lumped (ideal-valve) estimate at the same point.

It is not a 30 s run simulation. The motor speed is held constant and the case runs for a couple of revolutions.

## 2. Quick start
Run everything from WSL. Docker and the OpenFOAM image must work first: see [openfoam-setup.md](openfoam-setup.md).

```sh
python3 src/openfoam/vane/vanecfd.py run hp1 --preset hp   # start (background container)
python3 src/openfoam/vane/vanecfd.py status                # state, revolutions, ETA
python3 src/openfoam/vane/vanecfd.py post hp1              # summary and lumped comparison
python3 src/openfoam/vane/vanecfd.py table hp1 lp1         # markdown table of several cases
python3 src/openfoam/vane/vanecfd.py stop hp1              # stop a running case
```

Useful flags: `run --wait` (block until finished), `run --restart` (continue an existing case), `post --plot` (also write a PNG).

- Cases live in `$VANE_CASES`, default `~/vane-cfd-cases`. This is outside the repository on purpose. Windows-mounted folders (`/mnt/c/...`) are very slow for OpenFOAM file I/O.
- The custom motion library (`libvaneMotion.so`) builds itself on the first `run`. It goes into `src/openfoam/vane/build/`.
- A name that already has a run is refused. Pick a new name, use `--restart` to continue it, or `--force` to delete it and start again.
- To run many cases, list them in a JSON file and use `queue`. It starts each case when enough cores are free:

```sh
# jobs.json: [{"name": "hp_gap15", "preset": "hp", "set": ["gap=0.015e-3", "rpm=3000"]}, ...]
python3 src/openfoam/vane/vanecfd.py queue jobs.json --cores 40
```

## 3. Changing the design
Pass overrides with `--set key=value`. Lists use commas. Values are in SI unless noted. All defaults are in `DEFAULTS` in `src/openfoam/vane/vane_case.py`; an unknown key is rejected.

| Parameter | Unit | Meaning |
|---|---|---|
| `Rh` | m | Housing (stator) radius |
| `ecc` | - | Rotor offset e divided by Rh |
| `L` | m | Axial length of the stage |
| `n_vanes` | - | Number of vanes |
| `vane_t` | m | Vane thickness (assumed 2 mm, not fixed in the design notes) |
| `gap` | m | Vane tip clearance (the lumped model's leak gap) |
| `seal_clear` | m | Rotor-to-stator clearance at the seal line. Must be larger than `gap` |
| `inlet`, `exhaust` | deg | Port arc, measured from the seal line in the direction of rotation: `start,end` |
| `inlet_area`, `exhaust_area` | m2 | Geometric port area. `none` = whole arc open |
| `cd_port` | - | Discharge coefficient: CFD throat area = `cd_port` x area |
| `rpm` | rpm | Shaft speed |
| `p_in`, `T_in` | Pa abs, K | Total pressure and temperature upstream of the inlet port |
| `p_out`, `T_back` | Pa abs, K | Back pressure at the exhaust, and temperature of air drawn back in |
| `revs` | - | Revolutions to simulate |
| `avg_pitches` | - | Average the last N vane pitches for the result |

Mesh and solver knobs (`dphi`, `n_rad`, `n_tip`, `max_co`, `nproc`) also exist. Leave them alone unless you know why.

Examples:
```sh
# move the inlet port to 30-80 deg after the seal line
python3 src/openfoam/vane/vanecfd.py run hp_in30_80 --preset hp --set inlet=30,80
# tighter tip gap (0.015 mm) at a lower speed
python3 src/openfoam/vane/vanecfd.py run hp_gap15 --preset hp --set gap=0.015e-3 --set rpm=3000
# open the exhaust fully and run 3 revolutions
python3 src/openfoam/vane/vanecfd.py run hp_ex --preset hp --set exhaust_area=none --set revs=3
```

Pressures are absolute in Pa. The code has a helper `psig()` (gauge psi to Pa abs), but `--set` takes plain numbers, so write `p_in=445000`, not `49.8 psig`.

### Presets
`--preset` picks a stage and its operating point. The operating points are the lumped model's t = 0 state on the measured supply (compound 22/59 cc, offset 0.30, ports on both faces, 4:1, 16 ohm).

| Preset | Stage | Operating point |
|---|---|---|
| `hp` (default) | High-pressure stage, the `DEFAULTS` | 4,095 rpm, 49.8 psig in (hose outlet), 18.6 psig back pressure (interstage) |
| `lp` | Low-pressure stage: bigger housing, longer, own port | 18.6 psig in at 245 K (interstage state), atmosphere out |
| `single` | Best single vane on the measured supply: 20 cc, offset 0.35, 50% close, 8:1, 30 ohm | 10,642 rpm, 35.1 psig in, atmosphere out |

## 4. How the model works
- **Frame.** Rotor axis at the origin, stator centre at (+e, 0), rotation counter-clockwise about +z. The largest gap is at +x, the seal line at -x. Port angles are degrees from the seal line in the direction of rotation, as in the design notes.
- **Rotor mesh.** A block-structured crescent between rotor and stator, one cell thick in z. It rotates with the rotor and stretches so the chamber follows the stator. Each vane tip keeps a constant clearance. Mesh topology never changes.
- **Port stubs.** The ports are stationary meshes outside the stator. They join the rotating mesh through a sliding (non-conformal) interface on the stator surface. Stator faces not over a port stay a wall.
- **`vaneMotion` library.** Custom OpenFOAM mesh motion. Every moving point is advanced in angle by omega x t and keeps its fractional radial position within its layer (chamber layer, thin tip layer). Rotor surface and vane sides turn rigidly. Port stubs do not move.
- **Boundary conditions.** Inlet: total pressure `p_in`, ramped up from the back pressure over the first 5% of a revolution, with total temperature `T_in`. Outlet: total pressure `p_out`, with temperature `T_back` for any backflow. Rotor and vane walls move with the rotor, other walls are no-slip.
- **Solver.** `foamRun -solver fluid`, compressible, laminar, perfect gas with constant viscosity, adjustable time step (Courant limit `max_co`), run in parallel on `nproc` cores. Torque comes from forces on the rotor and vane patches. Inlet and outlet mass flow are logged each few steps.

## 5. What it does and does not capture
| Resolved | Idealised | Missing |
|---|---|---|
| Cell filling, expansion and exhaust at speed | Ports are radial slots through the stator with a throat of area `cd_port` x area. Real ports are axial kidneys in the end plates | End-face (axial) leakage |
| Tip-gap leakage past the vanes and across the seal land | Leakage is tip-gap only: 2 x L x gap, versus the lumped model's larger leak area | Vane friction |
| Vane thickness and port timing | Wedge-shaped vanes (constant angular width, thickness 2 mm is an assumption) | 3D effects |
| Compressible flow with real heating and cooling of the air | Laminar flow, perfect gas | Turbulence model |
| | One stage at a time. HP and LP are run separately, with the interstage pressure taken from the lumped model | Coupled HP + LP behaviour |

## 6. Outputs
`post` prints, per case: revolutions done, windows averaged, whether the result is converged (change in torque and mass flow between windows), then two comparison tables against the lumped estimate at the same operating point.

| Lumped mode | What it is |
|---|---|
| `cfd` | Geometry-matched: same rotor radius, wedge vanes, tip-only leak area (2 x L x gap). This is the fair comparison |
| `design` | The design model as written: zero-thickness vanes, full leak area including end faces. Shows how far the real design assumptions are from what 2D can resolve |

`table` prints one markdown row per case: operating point, convergence, torque, power, mass flow and specific work (CFD / lumped estimate), the estimated leak flow, and the design-model power, flow and specific work.

Files written in the case folder:
- `vane_result.json`: headline numbers, convergence, settings.
- `vane_ptheta.csv`: chamber pressure against shaft angle.
- `<name>.png`: pressure-angle plot, only with `post --plot` (needs matplotlib).
- Also `vane_case.json` (inputs), `log.foamRun` (solver log) and the OpenFOAM case files.

## 7. Run cost and settings
Measured on the team workstation (48 threads, WSL2), default mesh of about 6,700 cells:

| Setting | Default | Effect |
|---|---|---|
| `revs` | 2.0 | 1.5 is enough: results change by less than 1% after about 1 revolution |
| `nproc` | 4 | Cores per case. The mesh is small, so use 3 or 4 and run more cases side by side |
| `max_co` | 2 | Courant limit for the time step. **Do not raise it.** At 5 the run is 3 times faster, but the inlet flow is noisy and about 80% too high. A check at 1 changed torque by 0.3% and flow by 2% |
| `n_tip` | 2 | Cells across the tip gap. **Do not use 1.** The flow is then not believable (see section 8) |
| `dphi`, `n_rad` | 1.0 deg, 16 | Mesh size. A finer mesh (`dphi=0.6`, `n_rad=24`, 16,300 cells) takes about 2.5 times longer per revolution and changes torque by 0.3% and flow by 2% |
| `transonic` | false | Transonic pressure equation. A check with it on changed torque by less than 0.1% and flow by 1% |

- One case takes 45 to 90 minutes for 1.5 revolutions on 3 to 4 cores. Tighter gaps take longer, because the gap cells are smaller and the time step follows them.
- About 10 to 12 cases run at once on this machine. Running many cases in parallel is the best use of the cores.
- GPU acceleration is not used. OpenFOAM 11 has no GPU solvers, and the mesh is far too small to gain from one.

## 8. Preliminary results
Simulated 2026-12-05 and 2026-12-06 (UTC). Nothing here is measured. The full record, with per-stage numbers, is on the Notion page "Research — vane motor CFD vs lumped model (OpenFOAM, preliminary)".

The cases are the designs from the offset and leak-gap sweep in `src/air-motor-sim` (branch `advait/docs/air-motor-design`, commit 4a2d6e6), each at the model's operating point. Gap is 0.03 mm. Power is indicated power (gas work on the rotor), HP + LP.

| Design | Point | Power CFD | Power est-2D | Power model | Flow CFD, HP / LP | Flow model |
|---|---|---|---|---|---|---|
| 22/59 cc, offset 0.15 | start, 3,489 rpm | 409 W | 404 W | 415 W | 4.81 / 5.44 g/s | 7.85 g/s |
| 22/59 cc, offset 0.15 | t = 15 s, 2,721 rpm | 260 W | 253 W | 264 W | 3.63 / 4.11 g/s | 6.26 g/s |
| 16/44 cc, offset 0.15 | start, 4,892 rpm | 433 W | 425 W | 428 W | 4.86 / 5.54 g/s | 7.81 g/s |
| 22/59 cc, offset 0.20 | start, 3,613 rpm | 403 W | 402 W | 443 W | 4.94 / 4.99 g/s | 7.84 g/s |
| 22/59 cc, offset 0.30 | start, 3,698 rpm | 362 W | 370 W | 462 W | 4.30 / 4.34 g/s | 7.84 g/s |

"est-2D" is the lumped estimate in `cfd` mode and "model" is the design model (section 6).

![CFD against both estimates](../src/openfoam/vane/results/summary.png)

What the runs show:
- **Power agrees.** For the offset 0.15 designs the CFD is within 2% of the model.
- **Air flow does not, and this model cannot settle it.** The CFD uses 30 to 45% less air than the model. The difference is end-face leakage, which is about 78% of the model's leak area and is not in a 2D model.
- **HP and LP flows differ.** At offset 0.15 the LP stage takes 13% more air than the HP stage delivers at the model's interstage pressure. In the real machine the interstage pressure would settle lower.
- **The offset trend differs.** The model gains power with offset, the CFD loses it. The lumped estimate with the CFD's geometry (est-2D) loses it too, so the cause is the 2 mm vanes and fixed port angles, not the flow.
- **The pressure cycle matches.** The chamber pressure follows the ideal cycle, plus a recompression just before the seal line that the model leaves out. See `src/openfoam/vane/results/sw_s100_e15_g30_t0_hp.png`.

Checks on the HP stage of the first design: a Courant limit of 1, a finer mesh (16,301 cells) and the transonic pressure equation each change torque by 0.3% or less and flow by 2% or less.

Smaller gaps (22/59 cc, offset 0.15, start of run):
- **Gap 0.015 mm, 4,103 rpm.** Power 532 W CFD, 526 W est-2D, 561 W model. Flow 5.38 (HP) and 5.63 (LP) g/s CFD against 7.63 g/s in the model.
- **Gap 0.0075 mm, 4,421 rpm (medium to low confidence).** Power 594 W CFD, 595 W est-2D, 645 W model. Flow 5.6 to 6.1 g/s CFD against 7.49 g/s in the model. The HP stage has two cells across the gap and took about 6 hours; its inlet and outlet flow still disagree by 5%. The LP stage has one cell.
- **Why `n_tip=1` is not allowed.** Both gaps were first run with one cell across the gap. Inlet and outlet flow then disagreed by 7 to 13%, and the HP flow came out higher than the model's total. With two cells the 0.015 mm case balances within 2.3%.

## 9. Known limitations and next steps
- No end-face (axial) leakage. A 3D case, or an end-leak term calibrated to a 3D model, is needed.
- Ports are radial slots, not the real kidney ports. Model the kidney ports in 3D to get port timing and throttling right.
- Laminar only. Try a turbulence model (for example k-omega SST) and check how much it matters in the tip gap.
- HP and LP run separately with a fixed interstage pressure. A coupled run would let the interstage pressure settle by itself.
- Vane thickness, friction and gap are assumptions. Validate against measured torque, speed and flow once test data exists.
- Fixed operating point only. No run-down in time as the supply pressure falls.
