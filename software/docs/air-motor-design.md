# Hackallax air engine: design study handoff

Everything below is from simulation, not testing. Every model value marked GUESS
should be replaced with a measurement when one is available. All scripts are in
`src/air-motor-sim/` (plots and CSVs in `src/air-motor-sim/results/`). They need Python 3 with numpy and matplotlib.

---

## Compound vane: vane count, port timing and rotor geometry sweeps (2026-12-06 01:05 UTC) — CURRENT for the compound vane

Recorded by Claude for Advait. Simulation only; status: proposed. Compound rotary vane only, on the same
measured supply (`supply.py`) and solver (`compound_fast.py`) as the section below. The piston
recommendation below is unchanged (267 W vs about 171 W here at the 0.03 mm leak gap).

New in the model (`port_vane_sweep.py`): each stage has four port edges in degrees from the seal line
(where the rotor nearly touches the housing), in the direction of rotation: inlet opens / inlet closes /
outlet opens / outlet closes. Cutoff, expansion, blowdown and recompression follow from those edges and
the vane count; port areas follow the edges (HP outlet and LP inlet kidneys in series as the transfer
path, and an LP outlet port to atmosphere, `compound_fast.lp_back`). With the old timing and port areas it
reproduces `compound_fast.py` exactly (152 W / 233 W; stage coefficients equal to 2e-13).

GUESSES added (top of `port_vane_sweep.py` / `geometry_sweep.py`):
- Friction vs vane count: eta = 1 − 0.30 (0.5 + 0.5 N/6), i.e. 0.70 at 6 vanes, 0.65 at 8. Every result is
  also given with 0.70 for all counts ("flat"), because this guess decides the vane count.
- Slots: 3 mm vanes, at least 1.5 mm of rotor between slots at the slot bottom; rotor length at least 10 mm.
- Vane retention as before (40% of the vane stays in the slot, 6 mm hub radius).
- Not modelled: vane thickness taking cell volume, ports opening gradually, several vanes in series
  cutting leakage, swept or offset vane slots, friction depending on rotor size.

**Recommended compound vane (proposed), 5:1 gear, 16 Ω: about 171 W average / 256 W peak (5.1 kJ);
186 W / 278 W with flat friction.** The original 6-vane timing gave 151 W / 231 W.

| | HP | LP |
|---|---|---|
| Displacement | 16 cc/rev | 44 cc/rev |
| OD (housing bore) | 44 mm | 62 mm |
| ID (rotor diameter) | 37.8 mm | 51.5 mm |
| Rotor offset | 3.1 mm (0.14 of housing radius) | 5.3 mm (0.17) |
| Axial length | 19 mm | 22 mm |
| Vanes | 8 | 8 |
| Inlet port | 25° to 110° | 55° to 90° |
| Outlet port | 200° to 330° | 200° to 290° |

Findings (30 s average W, leak gap 0.03 mm, friction growing with vane count unless stated):
- **Inlet close is the only port edge that matters much.** HP 100–115° and LP 85–95° are within 1 W of
  the best for 8 vanes; closing at 70° costs 5–30 W, at 50° about half the power. The two stages do not
  interact (HP × LP inlet close crossed in `port_vane_sweep.py --fine`).
- Other edges are flat within about 5 W. Keep HP outlet close at 310–330° (270° costs about 9 W), LP
  outlet close at 290–310° (350° costs 4–10 W), HP inlet open no later than about 55°.
- **Vane count, same on both rotors** (original 16/44 cc, bore 36/51 mm): 4: 143, 6: 164, 7: 167, 8: 167,
  9: 164, 10: 160, 12: 149 W. Flat friction: 132, 164, 174, 181, 188, 191, 197 W. 9 or more vanes leave
  less than 1.5 mm of web on the HP rotor.
- **Mixed counts** (`mixed_vane_sweep.py`): no gain with friction growing (6 HP / 8 LP ties 8/8 at 167 W).
  With flat friction 8 HP / 12 LP gives 191 W / 283 W; the LP rotor has room for 12 vanes (1.7 mm web).
- **Geometry** (`geometry_sweep.py`, buildable designs only): 16/44 cc is still the best displacement
  pair. Bore optimum HP 44 mm / LP 62 mm (HP 30: 158, 36: 170, 44: 172, 54: 170, 66: 166 W; LP 42: 160,
  51: 166, 62: 172, 76: 168, 92: 165 W). LP offset 0.17–0.18 is best and needs the 62 mm bore to hold its
  vanes; HP cannot be built above about 0.17. Gear 5:1 best (3: 155, 4: 164, 5: 171, 6: 168 W).
- The whole set of changes is worth about 20 W (151 → 171 W); most comes from the inlet-close angles and
  8 vanes. The leak gap, friction and retention guesses matter more than the geometry.

Method and cost: stages alternated (sweep HP with LP held, then LP, twice) instead of a full cross;
displacement pair and gear crossed in full. Runs: broad 4,388 designs / 43 s, fine 9,940 / 74 s, mixed
8,658 / 107 s, geometry 6,812 / 169 s, geometry `--big` 5,138 / 53 s, one core. Outputs:
`results/port_vane_sweep.*`, `results/port_vane_sweep_fine.*`, `results/mixed_vane_sweep.*`,
`results/geometry_sweep.*`, `results/geometry_sweep_big.*`.

Build notes from this session (judgement, not modelled): use straight radial vanes; the radial vane
length only needs to be about 3.3 × the offset (about 10 mm HP, 18 mm LP); the vanes need springs or air
under them to seal at start-up.

---

## Fast sweeps on the tank-model supply, script reorganisation (2026-12-05 23:07 UTC) — CURRENT

Recorded by Claude for Advait. Simulation only. Same supply physics as the tank-model rerun below
(4a2d6e6), now in one module, `supply.py`, which every current script imports. `compound_fast.py`
solves the compound vane vectorised, one tank per design, with the vane-retention check and leak gaps
0.03 / 0.015 / 0.0075 mm; `offset_leak_sweep.py` now runs on it (360 designs in about 6 s). The old
200 psig drivers moved to `src/air-motor-sim/legacy/`. It reproduces the tank-model rerun exactly
(piston 267/360 W; compound ×0.75, offset 0.15, 5:1, 20 Ω 149/230 W). Outputs: `results/compound_fast.*`,
`results/real_supply.*`, `results/offset_leak_sweep.*`, `results/inlet_leak_study.txt`.

| Design (leak gap 0.03 mm) | Key settings | Average | Peak |
|---|---|---|---|
| **Piston 150 cc (best)** | 40% cutoff, 1:1, 12 Ω | **267 W** | **360 W** |
| Piston 225 cc | 30% cutoff | 269 W | 368 W |
| Compound vane 16/44 cc, offset 0.15 (buildable) | ×0.75, both-face ports, 5:1, 16 Ω | 152 W | 233 W |
| Compound vane, offset 0.30 (not buildable) | | 173 W | |
| Single vane, offset 0.15 / 0.35 | | 145 / 162 W | |

- Buildable compound vs leak gap: 152 W at 0.03 mm, 223 W at 0.015 mm, 265 W at 0.0075 mm.
- **Recommendation unchanged (proposed): build the piston**, about 267 W average / 360 W peak.

---

## Rerun with the tank model (2026-12-05 23:00 UTC) — superseded by the fast-sweep section above (same physics)

Recorded by Claude for Advait. Simulation only. `real_supply.py` now fits the hose to the flowing gauge
readings and runs a 15 gal tank mass balance from 121 psig static, drained by the engine's own flow
(see the supply-model check below for why). With the hose open to air the tank model matches all six
readings within ±1.1 psi. Output: `results/real_supply.txt`, `results/real_supply.png`,
`results/inlet_leak_study.txt`.

| Design | Key settings | Average | Peak |
|---|---|---|---|
| **Piston, 150 cc (best)** | 40% cutoff, 1:1 direct, 12–16 Ω | **267 W** | **360 W** |
| Compound vane 22/59 cc, offset 0.30 (not buildable) | both-face ports, 4:1, 16 Ω | 165 W | 253 W |
| Compound vane 22/59 cc, offset 0.15 (buildable) | both-face ports, 4:1, 16 Ω | 145 W | 226 W |
| Single vane 20 cc, offset 0.30 / 0.15 | 50–60% close, 6:1 | 152 / 137 W | 230 / 206 W |

- 12 Ω is the lowest load in the grid; 16 Ω gives 266 W, so the optimum is flat.
- Piston cutoff: 100% (75 cc) 168 W, 70% 224 W, 50% 258 W, 40% 267 W.
- **Inlet valve loss on the piston** (60, 40, 25 mm²): 258 to 265 W, under 3% loss. The hose throttles the flow, not the valve.
- **Air use:** piston 178–183 g at 43–45 J/g; compound 189 g at 26 J/g; single vane 198 g at 24 J/g.
- **Leakage at the start:** compound HP stage leaks 3.2 of 7.8 g/s and LP stage 2.4 g/s; single vane leaks 2.3 of 8.2 g/s (28%).

Vane leak-gap sensitivity (offset 0.30 compound and 0.35 single vane, both **not buildable**; average / peak):

| Leak gap | Compound vane | Single vane |
|---|---|---|
| 0.03 mm (model default) | 165 / 253 W | 155 / 235 W |
| 0.015 mm | 230 / 334 W | 210 / 301 W |
| 0 mm (no leakage) | 316 / 431 W | 291 / 387 W |

- Only a perfectly sealed compound vane beats the piston, and these offsets cannot hold their vanes.
- **Recommendation (proposed, not accepted): build the piston.** Event-day estimate about 267 W average / 360 W peak.

---

## Supply-model check and through-hole offset sweep (2026-12-05 22:30 UTC) — led to the rerun above

Recorded by Claude for Advait. Simulation only. Scripts: `src/air-motor-sim/supply_check.py` and
`src/air-motor-sim/offset_leak_sweep.py`; output in `results/supply_check.txt`,
`results/offset_leak_sweep.csv` and `results/offset_leak_sweep.png`.

### Supply model: two issues in `real_supply.py`

1. **The decay curve is pinned to the static reading.** It passes through 121 psig at t = 0 (gauge
   before the valve opens) and sits 2 to 9 psi above every reading taken while air flowed
   (+8.9, +8.9, +6.6, +5.1, +2.8, +2.0 psi at 4.5 to 30.5 s). A least-squares fit of the same form to
   the flowing readings is P = 123.9 psia·(1 + 0.00279 t)⁻⁶ (109 psig at 0 s, rms 0.6 psi). The hose
   friction fitted to it is higher (K = 133.5), so the hose passes less air.
2. **The tank follows the hose-only decay even with an engine attached.** The engine passes less air
   than the open hose, so the real tank drains more slowly. A tank mass balance (15 gal, n = 1.2) with
   the refitted hose reproduces all six hose-only readings within ±1.1 psi.

| Design | `real_supply` as committed | Refit curve | Refit hose + tank balance from 109 psig | **Tank balance from 121 psig (event day)** |
|---|---|---|---|---|
| Piston 150 cc, 40% cutoff, 1:1, 16 Ω | 273 W / 413 W | 216 / 314 | 231 / 315 | **266 W / 360 W** |
| Compound vane x0.75 (16/44 cc), offset 0.15, gap 0.03 mm, 5:1, 20 Ω | 165 / 280 | 115 / 191 | 122 / 191 | **149 W / 230 W** |

Values are 30 s average / best 1 s peak. Gear and load were not re-optimized per mode.

- **Best current estimate: the event-day column.** It uses the hose fitted to the flowing readings
  and a tank that starts at the expected ~120 psig and drains at the engine's own flow.
- The piston's lead grows: the vane is now about 56% of the piston (was about 60%).
- **Done 23:00 UTC:** `real_supply.py` now uses the tank balance (rerun above). `supply_check.py`
  was written against the earlier `real_supply.py` (commit 2fda11f); `results/supply_check.txt` holds
  its original output.

### Through-hole compound vane: offset × leak gap × size

Both-face ports, measured supply as in `real_supply.py` (the committed curve, before the correction
above, so these are about 25% optimistic in absolute terms). Offsets 0.15 to 0.40, sizes x0.75 to x2.0,
best of five gear/load pairs.

**Buildability (GUESS):** at full extension each vane keeps 40% of its length in its slot, and the slot
stops 6 mm from the centre (8 mm shaft plus a 2 mm wall). Under that rule **only offset 0.15 fits** in
every size; 0.20 is short by 2.6 to 3.6 mm. The 0.30 offset in the rerun below cannot hold its vanes.

| Leak gap | Best buildable (offset 0.15) | Best at any offset | Piston, same supply |
|---|---|---|---|
| 0.03 mm (default GUESS) | 165 W (x0.75, 5:1, 20 Ω) | 189 W (offset 0.35) | 273 W |
| 0.015 mm | 228 W (x1.0, 4:1, 16 Ω) | 245 W | 273 W |
| 0.0075 mm | 266 W (x1.0, 4:1, 16 Ω) | 279 W | 273 W |

- Offset gains flatten above about 0.30, and offsets above 0.15 are not buildable under the rule above.
- Leak gap matters far more than offset. Even at a 0.0075 mm gap, which is very hard to machine and hold
  cold, the buildable vane only ties the piston.
- x0.75 is the smallest size swept and was best at 0.03 mm, so a smaller motor might do slightly better.
- **Recommendation (proposed, not accepted): build the piston.**

---

## Rerun on the measured supply (2026-12-05 21:25 UTC, `real_supply.py`) — superseded by the tank-model rerun at the top; SUPERSEDES the ~1 kW results below

Supply: tank starts at 121 psig and follows the video decay (P = 135.7 psia·(1 + 0.00319 t)^-6).
Regulator fixed, wide open. Hose 25 ft × 1/4" ID plus fittings, isothermal compressible pipe flow
with friction fitted to the hose-only test. With an engine attached, about 55 psig reaches the
engine at the start and about 40 psig at 30 s; flow falls from 9 to 5 g/s. **The hose is the
bottleneck.** Plot: `src/air-motor-sim/results/real_supply.png` (regenerate by running `real_supply.py`).

| Design | Key settings | Average | Peak |
|---|---|---|---|
| **Piston, 150 cc (best)** | 40% cutoff, 1:1 direct, 16–20 Ω | **273 W** | **410 W** |
| Piston, 225 cc | 30% cutoff | about the same (270–275 W plateau) | |
| Compound vane 22/59 cc | offset 0.30, ports on both faces, 4:1, 16 Ω | 182 W | 310 W |
| Single vane 20 cc | offset 0.30–0.35, 50% close, 8:1, 30 Ω | 177 W | 287 W |

- Caveat: piston runs leave out valve losses; vane runs include port losses, so the piston's lead is overstated.
- The sim now favours the piston; the engine choice is still open (proposed, not accepted).
- The biggest lever is the supply side (hose length and ID, fittings), if the rules allow.

---

## Why the engine inlets differ, and vane leak-gap sensitivity (2026-12-05 21:31 UTC) — superseded by the tank-model rerun at the top

Same measured supply as the rerun above. Script: `src/air-motor-sim/inlet_leak_study.py` (uses real_supply, compound_ported, vane_motor, engine_layouts, optimize_run).

| Engine | Hose-outlet psig at 0 / 15 / 30 s | Flow | Air used | Work per gram | Average |
|---|---|---|---|---|---|
| Piston 150 cc | 55 / 46 / 39 | 8.6 → 4.5 g/s | 191 g | 43 J/g | 273 W |
| Compound vane | 50 / 40 / 32 | 8.8 → 4.9 g/s | 200 g | 27 J/g | 182 W |
| Single vane | 35 / 28 / 23 | 9.3 → 5.3 g/s | 214 g | 24 J/g | 177 W |

- **Vane leakage causes the gap.** At the start, 3.4 of the 8.8 g/s leaks past the HP stage and 2.6 g/s bypasses the LP stage. Air that leaks does no work, so the vanes get fewer joules per gram.
- **Piston inlet valve is not the limit.** With an inlet valve area of 60, 40 or 25 mm² the piston gives 268 to 272 W. The hose throttles the flow, not the valve.

Vane leak-gap sensitivity (average power):

| Leak gap | Compound vane | Single vane |
|---|---|---|
| 0.03 mm (model default) | 182 W | 177 W |
| 0.015 mm | 244 W | 228 W |
| 0 mm (no leakage) | 315 W | 297 W |

- **Recommendation (proposed): build the piston**, unless the vane gaps can be held below about 0.015 mm.
- Caveat: piston ring blow-by is not modelled, so the piston figure is also somewhat optimistic.

---

## 0. Current status (2026-12-05)

- ~~Chosen design~~ (superseded by the measured-supply rerun above). Earlier choice: compound vane motor, HP 22 cc/rev and LP 59 cc/rev rotors on one shaft, 4:1 single spur stage to the **Baldor 2 hp**, 20 Ω load, regulator about 90 psig. Simulated 1,046 W average and 1.94 kW peak (section 3.9).
- **Change in progress:** the HP exhaust and LP inlet are being merged into **one through-hole in the middle plate** (LP housing clocked so its inlet kidney sits inside the HP exhaust arc). `compound_ported.py` models this with real port areas.
- **Pending:** a sweep of rotor offset and regulator pressure for the through-hole layout is still running. Its results are **not** in this document yet; the numbers below were computed before the through-hole change and assume ideal ports, so expect them to drop once port restriction is included.
- Nothing here has been measured. Every GUESS should be replaced by a test value.
- **2026-12-05 measurement:** the hose blowdown test (`docs/tests/hose-blowdown-01.md`) measured
  ~14 g/s (~25 SCFM) with nothing downstream. The 0.20" hose orifice below passes ~50 g/s, so
  all results here are likely optimistic until the supply restriction is refit (about a 0.13"
  equivalent orifice) and the studies are rerun.
- **Correction (2026-12-05 21:00 UTC, confirmed by Advait):** the test tank started at about
  121 psig, not 200, and that is the starting pressure for the event too. The regulator is fixed,
  wide open (within 0-5 psi of the tank) and cannot be adjusted. Measured supply is about 13
  falling to 7 g/s (~0.13" equivalent orifice). The 200 psig charge, 0.20" orifice and regulator
  sweeps below are superseded; a sim rerun on the measured supply is pending.

---

## 1. Challenge constraints (from the Hackallax spec PDF)

- **Task:** a compressed-air engine drives a DC motor used as a generator, for one
  30 s timed run.
- **Score:** electrical power into the load resistor, P = V²/R. It is measured two
  ways: the 30 s average and the best 1 s peak. **The team cares about the average
  more.**
- **Air supply:** one DeWalt 15 gal tank (possibly 2 or 3), rated 225 psi max. It is
  charged, then the compressor (1.6 hp, 5 SCFM at 90 psi) is switched off for the
  run.
- **Connection:** 1/4" shop hose with 1/4" industrial quick-disconnects. The engine
  must have a 1/4" NPT male to quick-connect fitting.
- **Generator:** pick **one** of these four. A gearbox between engine and generator
  is allowed.

| Motor | Rated power | Rated speed | V/rpm | N·m/A | Winding R | No-load torque | Max cont. current |
|---|---|---|---|---|---|---|---|
| Pittman 12 V 14203S010 | 46 W | 3,000 rpm | 0.00342 | 0.0327 | 0.37 Ω | 0.011 N·m | 4.5 A |
| Pittman 24 V 14203S009 | 46 W | 2,950 rpm | 0.00685 | 0.0654 | 1.38 Ω | 0.011 N·m | 2.8 A |
| Baldor 1 hp CDP3450, 90 V | 746 W | 2,500 rpm | 0.0333 | 0.318 | 0.425 Ω | 0.22 N·m | 9.7 A |
| Baldor 2 hp CDP3590, 180 V | 1,492 W | 2,500 rpm | 0.0715 | 0.682 | 0.494 Ω | 0.48 N·m | 10 A |

- **Load bank:** 6 × 1 Ω, 4 × 10 Ω and 2 × 33 Ω, each 1,000 W. These can be
  combined in series and parallel. Power lost in the motor windings is not scored.
- **Shaft coupling:** a 6-tooth straight-sided spline hub on the dyno (32.0 mm major
  diameter, 28.0 mm minor, 7.0 mm teeth, 33 mm long). Your female socket should be
  32.5 / 28.5 / 7.5 mm and 32 mm deep, giving 0.25 mm clearance per face.
- **Small-motor mount:** a 150 mm face with 4 × M5 inserts on a 130 mm bolt circle.

---

## 2. Model assumptions (values exactly as used in the scripts)

### Air supply and tank
| Item | Value | Status |
|---|---|---|
| Charge pressure | 200 psig (tank is rated 225) | GUESS |
| Tank volume | 15 US gal = 0.0568 m³ | spec |
| Ambient and initial temperature | 70 °F (21 °C), 14.696 psia | GUESS |
| Gas | ideal dry air: R = 287.05 J/kg·K, k = 1.4 | |
| Tank thermal model (early scripts) | polytropic, n = 1.2 | GUESS, superseded |
| Tank thermal model (thermal_run.py onward) | full energy balance on the air, with wall heat input hA·(T_wall − T) | |
| Wall heat transfer hA | 15 W/K (about 15 W/m²K × 0.9 m²). 40 W/K was also tried. | GUESS |
| Wall temperature | held at ambient (steel heat capacity ≈ 10× the air's) | assumption |
| Hose + both quick-disconnects | one equivalent orifice, 0.20" diameter, Cd 0.70 | GUESS, biggest unknown |
| Orifice flow | ideal compressible flow, choked when P_down/P_up < 0.528 | |
| Regulator | ideal: P_out = min(set point, available), no droop | assumption |
| Throttling (hose, quick-disconnects, regulator) | isenthalpic, so no temperature change (Joule-Thomson effect ignored) | assumption |
| SCFM reference | 14.696 psia, 60 °F | |

### Generator and load
- Baldor 2 hp: Kt = Ke = 0.682, Rw = 0.494 Ω, drag 0.48 N·m, max 10 A.
  - Speed allowed up to **3,000 rpm**, about 20% over the 2,500 rpm rating (GUESS).
- Baldor 1 hp: Kt = Ke = 0.318, Rw = 0.425 Ω, drag 0.22 N·m, max 9.7 A, ≤ 3,000 rpm.
- Pittmans are excluded everywhere: they top out at about 40 to 46 W.
- Generator speed comes from the torque balance:
  η·W_rev·G/(2π) = Kt·I + drag, with I = Ke·ω/(R_L + Rw).
  - The engine therefore slows as the tank drains.
- Load resistor R_L is swept and chosen for the best average.
- Early scripts (optimize_run, sweep_80scfm, thermal_run, cutoff_run) used a flat
  80% generator efficiency instead of this model.

### Engine cycle (piston and vane)
- Ideal-valve indicated cycle for each chamber or cell:
  - Admission at P_in up to the cutoff/close point c (as a fraction of stroke).
  - Adiabatic expansion to the end of stroke.
  - Exhaust to atmosphere, with no recompression.
- Clearance (dead) volume is refilled from atmospheric to P_in every cycle.
- Work per rev = α·P_in − β·P_atm. This is exactly linear in P_in.
  - Over-expansion below atmospheric late in the run is included as negative work.
- Full-admission work per kg = R·T_in·(1 − P_atm/P_in).
- The engine is at the tank air temperature on entry, so cold air does less work.
- Not modelled:
  - Heat transfer inside the cylinder.
  - Port throttling at speed.
  - Generator rotor spin-up inertia.
  - Uniflow-style recompression.

### Losses
| Item | Value | Status |
|---|---|---|
| Engine efficiency, early scripts | 50% of full-admission work | GUESS, superseded |
| Piston mechanical efficiency (engine_layouts, piston_regulated) | 0.60 of indicated work, same for both layouts | GUESS |
| Vane mechanical efficiency | 0.70 of indicated work, with leakage modelled separately | GUESS |
| Gear train | 96% per spur stage: 0 stages at 1:1, 1 stage up to 5:1, 2 stages up to 25:1 | GUESS (95–97% typical) |
| Gear train in piston_regulated.py | 0.95 when G ≠ 1 | GUESS |

- **Vane leakage:** a choked bypass orifice A_leak = g·(2L + 8e + 4·r·β) with gap
  g = 0.03 mm and Cd 0.8 (GUESS). Leaked air does no work.
  - In the compound motor, HP leakage goes to the interstage line, so the LP motor
    still uses it. LP leakage goes to atmosphere.
- **Calibration check:** a 150 cc vane motor at 90 psig and 2,500 rpm, full
  admission, gives 1.04 hp per 33 SCFM with 18% leakage. Commercial vane motors
  give about 1 hp per 33 SCFM.

### Piston geometry
- Stroke 40 mm. Crank radius / rod length = 0.25.
- **2 × single-acting at 90°:**
  - Each cylinder is 49 mm bore × 40 mm stroke, 75.4 cc. Total 150.8 cc/rev.
  - Clearance 6 cc per cylinder (8%).
- **1 × double-acting:**
  - 49.6 mm bore × 40 mm stroke with a 12 mm rod.
  - Head end 77.3 cc plus rod end 72.8 cc gives 150.1 cc/rev.
  - Clearance 7 cc per end. That is 9.6% on the rod end, because the rod gland adds
    passage volume.
- Generator rotor inertia for the ripple estimate: 0.005 kg·m² (GUESS).

### Vane geometry (all vane scripts)
- N = 6 vanes. Vane pitch β = 60°.
- Rotor offset e = 0.15 × housing radius Rh. Rotor radius r = Rh − e.
- Axial length L = 1.5 × Rh.
- Cell volume vs angle is integrated exactly from the offset-circle geometry.
  - V_min (cell at the seal line) is about 1.7% of the swept volume and acts as
    clearance.
- "Inlet close" c = (V_close − V_min) / (V_max − V_min).
- Tip speed = ω × (r + 2e). Limits:
  - Mach ≤ 0.8 against the speed of sound at the coldest cell air (requested;
    never binds).
  - Practical tip limit of 50 m/s, accepted because there are only a few runs.
    25 m/s was also run as a wear-safe case.
- Compound motor: both rotors on one shaft. LP dimensions = HP × scale, so the
  volume ratio is scale³.
  - Interstage temperature = T_in − (HP indicated work per kg)/cp, with no reheat.

---

## 3. Every design evaluated, with results

Unless noted, all results use a 15 gal tank at 200 psig, the 0.20" hose orifice, and
a 30 s run.

### 3.1 First blowdown script (tank_blowdown.py)
- Defaults: 5 gal tank, open 1/4" NPT port (0.364" Sch 40 bore), Cd 0.7.
- The tank empties in about 4 s, which showed the engine itself must restrict the
  flow.
- Energy at the defaults was 14 to 26 kJ (isothermal definition).

### 3.2 Constant regulated pressure vs sliding pressure (optimize_run.py, early model)
- Held at a constant pressure for the full 30 s, the best is about **50 psig and
  30 SCFM: about 470 W average.** About half the air is left in the tank.
- **Better:** regulator wide open, engine sized to draw about **80 SCFM** at full
  pressure (0.23" equivalent orifice). This gives about **650 W average and
  1.36 kW peak.**
  - The best-average and best-peak setups are nearly the same.
- At 225 psig the same setup gives about 750 W average and 1.5 kW peak.
- With the 80 SCFM engine (sweep_80scfm.py), the engine inlet runs from 136 to
  17 psig and flow from 80 to 19 SCFM. The engine inlet sits 30 to 60 psi below the
  tank because of the hose and quick-disconnects.

### 3.3 Thermal effects (thermal_run.py, 80 SCFM engine, full admission)
| Case | Average | Peak | Tank air at end |
|---|---|---|---|
| Isothermal tank | 689 W | 1,368 W | 21 °C |
| Early model (n = 1.2, work at ambient T) | 653 W | 1,364 W | −46 °C |
| Adiabatic, no wall heat | 523 W | 1,348 W | −93 °C |
| **Adiabatic + wall heat 15 W/K (default)** | **562 W** | 1,348 W | −41 °C |
| Adiabatic + wall heat 40 W/K | 600 W | 1,349 W | −17 °C |

- Cooling costs about 15% of the average.
- Full-admission engines add no in-cylinder expansion cooling.

### 3.4 Cutoff sweep (cutoff_run.py, thermal model, engine sized for best average at each cutoff)
| Cutoff | Average | Peak | Engine cc/rev at 2,500 rpm |
|---|---|---|---|
| 100% | 563 W | 1,308 W | 82 |
| 70% | 738 W | 1,729 W | 117 |
| 50% | 855 W | 1,967 W | 149 |
| 40% | 907 W | 2,127 W | 187 |
| 30% | 941 W | 2,179 W | 226 |
| 25% | 943 W | 2,123 W | 245 |

- Gains flatten below about 30% because of over-expansion late in the run.
- Ideal work per kg at 100 psig, 20 °C:
  - Full admission 73 kJ/kg
  - 75% cutoff 93 kJ/kg
  - 50% cutoff 114 kJ/kg
  - 23% cutoff (full expansion) 131 kJ/kg; exhaust −110 °C
  - Isothermal 173 kJ/kg

### 3.5 Generator choice (analysis)
- Pittmans: about 40 to 46 W maximum. Not usable.
- Baldor 1 hp: about 770 W maximum (current-limited at 2,500 rpm).
- **Baldor 2 hp is the pick.** It is about 90% efficient to the resistor and gives
  1.4 kW at about 2,050 rpm or more, with a 15 to 22 Ω load.

### 3.6 Piston layouts, 150 cc, direct drive, no regulator (engine_layouts.py)
- Generator limited to 3,000 rpm and 10 A.

| Cutoff | 2 × single (energy / avg / peak) | 1 × double (energy / avg / peak) |
|---|---|---|
| 100% | 20.0 kJ / 667 W / 1.71 kW | 19.8 kJ / 660 W / 1.69 kW |
| 90% | 21.9 / 732 / 1.87 | 21.7 / 723 / 1.85 |
| 80%* | 23.9 / 798 / 2.05 | 23.6 / 788 / 2.02 |
| 60%* | 28.3 / 942 / 2.47 | 27.9 / 928 / 2.43 |
| 40%* | 31.2 / 1,040 / 2.83 | 30.7 / 1,023 / 2.78 |

\* No resistor keeps the generator under 3,000 rpm and 10 A at the start.

Torque ripple at 100 psig:
- 2 × single at 90°: zero torque over 25% of each rev, 22 N·m peak against 10 N·m
  mean, about 6.5% speed ripple. It does not self-start from a quarter of positions.
- 1 × double: no torque gap, 16.5 N·m peak, about 2.2% speed ripple. It self-starts
  except at the two dead centres.
- Double-acting gives 1 to 2% less energy, because of higher clearance on the rod end.

### 3.7 Piston, 150 cc, with regulator cap and gear option (piston_regulated.py)
| Cutoff | 2 × single, average | 1 × double, average | Best regulator | Gearing |
|---|---|---|---|---|
| 100% | 669 W | 662 W | 70 psig | 1:1 |
| 70% | 860 W | 849 W | 70 psig | 1:1 |
| 60% | 931 W | 919 W | 80 psig | 1:1 |
| 50% | 978 W | 965 W | 80 psig | 1:1 |
| **40%** | **1,012 W** (peak 1.74 kW) | **1,000 W** | **100 psig** | **1:1, 20 Ω** |

Regulator sweep at 40% cutoff:

| Regulator | Average |
|---|---|
| 40 psig | 616 W |
| 50 psig | 867 W |
| 60 psig | 929 W |
| 70 psig | 967 W |
| 80 psig | 978 W |
| **100 psig** | **1,012 W** |
| 125 psig | 903 W |
| open | 730 W |

- The regulator holds 100 psig for the first ~7 s. This keeps the generator within
  its limits.
- All results are within the generator limits.

### 3.8 Single vane motor with early inlet close (vane_motor.py)
- Run with stage-based gear losses and 50 m/s tips. The best design is:
  - 42 cc/rev, 50 mm housing bore, 37.5 mm long.
  - **Inlet close 40%** (2.44× expansion), **regulator 70 psig**.
  - **5:1 single spur stage**, 20 Ω load.
- That gives **964 W average and 1.88 kW peak**, with 42 m/s tips (Mach ≈ 0.15).
- Earlier, with a flat 0.95 gear efficiency: 953 W at 60 psig, 6:1.
- Wide open regulator: about 615 W. Leakage rises from 20% to 48% of the air.
- **Tips ≤ 25 m/s:** 73 cc, 60 mm bore, 50% close, 60 psig, 3:1 gear. About 866 W
  average and 1.6 kW peak.
- **Direct drive, no gears:** 246 cc, 90 mm bore, 40% close, 60 psig. About 832 W.
- Full admission (best size): about 650 W.
- **Mach 0.8 never binds.** The worst case is about Mach 0.18. Vane wear limits tip
  speed long before Mach does.

### 3.9 Compound vane, both stages on one shaft into one Baldor 2 hp (compound_vane.py) — BEST RESULT
- **HP motor:**
  - 22 cc/rev
  - 40 mm housing bore, 30 mm long, 3.0 mm offset
  - **Inlet close 70%**
- **LP motor:**
  - 59 cc/rev, about **2.7×** the HP volume (scale 1.4)
  - 56 mm bore, 42 mm long, 4.2 mm offset
  - **Inlet close 50%**
- **Regulator 90 psig.** 70 to 80 psig is within 2%; 100 psig gives 980 W.
- **4:1 single spur stage** to the Baldor 2 hp, **20 Ω** load.
- Shaft speed is about 11,000 rpm. The generator runs up to about 2,800 rpm.
- Peak tip speed is 38 m/s. Peak current is 9.8 A.
- **Result: 31.4 kJ, 1,046 W average, 1.94 kW peak.**
- A larger volume ratio does worse: 4.9× gives 880 W.
- Before gear losses (flat 0.95), the best was 1,038 W.
- If the two stages are built as separate units and geared together, expect about
  4% more loss.
- **Through-hole update (pending):** the HP exhaust and LP inlet now share one
  through-hole in the middle plate. `compound_ported.py` adds real port areas (HP inlet
  kidney 18.5 mm² per face, transfer hole set by the 14.7 mm² LP inlet kidney). The
  offset and pressure sweep for this layout is still running.

### 3.10 Compound vane split: each stage direct to its own generator, no gears (compound_split.py)
| Generators (HP + LP) | Average (HP + LP) | Peak | Sizes |
|---|---|---|---|
| Baldor 2 hp + Baldor 2 hp | 907 W (523 + 383) | 2.13 kW | HP 116 cc, LP 317 cc, closes 70% / 70%, 80 psig, 30 Ω / 30 Ω |
| Baldor 1 hp + Baldor 2 hp | 892 W (296 + 595) | 2.09 kW | HP 116 cc, LP 200 cc, 80 psig, 12 Ω / 20 Ω |
| Baldor 2 hp + Baldor 1 hp | 876 W | 1.51 kW | |

- The split version is worse for two reasons:
  - Without gears, the motors must be big and slow, and big motors leak more.
  - Each generator has about 125 W of drag.
- It is **probably not allowed**: the spec says to pick one motor, and the scope
  reads one resistor.

### Summary ranking (30 s average, same loss assumptions)
| Rank | Design | Average | Peak |
|---|---|---|---|
| 1 | Compound vane, one shaft, 4:1 | 1,046 W | 1.94 kW |
| 2 | Piston, 150 cc, 40% cutoff, 100 psig, direct | 1,012 W | 1.74 kW |
| 3 | Single vane, 42 cc, 40% close, 70 psig, 5:1 | 964 W | 1.88 kW |
| 4 | Compound split, two generators | 907 W | 2.13 kW |
| 5 | Single vane, direct drive | 832 W | 1.99 kW |
| 6 | Full-admission engines | about 560–670 W | |
| 7 | Constant 50 psig for 30 s (early model) | about 470 W | |

- The top three are within the model's uncertainty. The biggest unknowns are the
  vane leakage gap and the hose restriction.

---

## 4. Final geometry and port angles (vane designs)

Angles are measured in the direction of rotation from the seal line (where the rotor
nearly touches the housing). The cell's largest volume is at 180°. These values are
computed from the model geometry: 6 vanes, offset 0.15·Rh.

- A cell disconnects from the inlet when its **trailing** vane passes the end of the
  inlet port. Trailing vane angle = cell centre − 30°.

| Inlet close | Cell centre at close | **Inlet port ends at** |
|---|---|---|
| 100% (full admission) | 180° | 150° |
| 70% (HP stage) | 120.5° | **90°** |
| 50% (LP stage) | 97.5° | **67.5°** |
| 40% (single vane) | 86° | **56°** |

Recommended port layout:

| Stage | Inlet | Exhaust |
|---|---|---|
| HP | 30° → 90° | 210° → 320° |
| LP | 30° → 67.5° | 210° → 320° |
| Single vane, 40% | 30° → 56° | 210° → 320° |

- The exhaust starts when the leading vane of a full cell passes 210°.
- The solid land between exhaust end and inlet start must be wider than the 60° vane
  pitch, so a cell is never open to both ports. Here it is 70°.
- The land between inlet end and exhaust start is much wider than 60° in every case.
- Note: an earlier chat estimate said "about 48°" for a 40% close; the computed value
  is 56°. The coordinator's summary quoted HP 15°–84°, LP 15°–60° and exhaust
  210°–310°. Those were not produced by these scripts. Use the computed table above,
  or recompute for the final dimensions.
- With the through-hole layout, the LP housing is clocked 200° so its inlet (230°–267.5°
  in the HP frame) sits inside the HP exhaust arc.
- Port the inlet through kidney slots in the end plates or the housing. Make the
  inlet end edge a **replaceable insert**, so the close point can be tuned by test.
- Vanes need springs, or inlet air fed under them, to seal at start.

### Exhaust temperatures, best compound design
These are worst-case figures: all indicated work leaves as shaft work, with no heat
from friction or the housing. Real air will be about 20–40 °C warmer.

| Time (s) | Tank air | After HP motor (interstage) | After LP motor |
|---|---|---|---|
| 0 | 21 °C | −38 °C | −102 °C |
| 5 | 2 °C | −53 °C | −113 °C |
| 10 | −16 °C | −67 °C | −119 °C |
| 15 | −28 °C | −76 °C | −120 °C |
| 20 | −34 °C | −80 °C | −118 °C |
| 30 | −33 °C | −77 °C | −106 °C |

### Piston engine, if chosen instead
- **Double-acting:** 49.6 mm bore × 40 mm stroke, 12 mm rod, 150 cc/rev.
- **Cutoff 40%** of stroke, which is about **72° of crank after TDC** (with rod
  ratio 0.25).
- Regulator 100 psig, direct drive to the Baldor 2 hp, 20 Ω.
- Valve options, best first:
  1. **Rotary disc valve on the crank.** The window length sets the cutoff; swap
     discs to tune. One disc can feed both ends of a double-acting cylinder with two
     windows 180° apart.
  2. Cam-driven poppet valves, about 72° inlet duration (four valves for
     double-acting).
  3. Bash (ball) valve with uniflow exhaust. Fixed cutoff; recompression is not
     modelled.
  4. Slide valve. Not recommended: it is hard to cut off below about 70%.

---

## 5. Build notes
- **Icing:** air reaches −40 to −120 °C. Fit a water separator ahead of the
  regulator. Keep exhaust ports large and short.
- **Materials:** use aluminum or steel for the interstage pipe and the LP housing.
  PLA and many printed plastics go brittle long before −100 °C. Allow extra vane
  clearance for thermal shrinkage.
- **Interstage pipe:** a finned metal pipe (adds a few percent and reduces icing). With the
  through-hole layout there is no separate pipe.
- **Regulator:** set by test at about 70–90 psig for vane designs and 100 psig for
  the piston. Regulating is better than running wide open in every design.
- **Generator limits:** stay at or under about 3,000 rpm and 10 A at the start of
  the run. The regulator is what keeps the start inside these limits.
- **Load bank combinations:**
  - 20 Ω = 2 × 10 Ω in series.
  - 22 Ω = 2 × 10 + 2 × 1.
  - 24 Ω = 2 × 10 + 4 × 1.
  - 30 Ω = 3 × 10.
  - 16 Ω = 10 + 6 × 1.
- **Measure, then refit the model:**
  - The engine-inlet pressure during a test blow (calibrates the hose restriction).
  - Leakage at stall (calibrates the vane gap).
  - The actual charge pressure.

---

## 6. Scripts

Current scripts (measured supply, tank mass balance), in `src/air-motor-sim/`. Results go to `results/`.

| Script | What it does |
|---|---|
| `supply.py` | The only supply source: hose fitted to the flowing gauge readings (123.9 psia fit), 15 gal tank mass balance from 121 psig, hose-only check, gauge readings. |
| `real_supply.py` | Piston, single vane and compound sweep (pruned grids; `--full` for the old wide grids). Compound runs via `compound_fast`. Writes `results/real_supply.png/.txt`. |
| `compound_fast.py` | Vectorised compound vane solver, one tank per design, vane-retention check, leak gaps 0.03/0.015/0.0075 mm. Writes `results/compound_fast.png/.txt`. |
| `offset_leak_sweep.py` | Through-hole compound: offset × leak gap × size × gear/load with the buildability check (360 designs ~6 s). |
| `port_vane_sweep.py` | Compound vane: vane count × port timing (four edges per stage, degrees from the seal line). `--fine` for 6–9 vanes with 5° inlet-close steps. |
| `mixed_vane_sweep.py` | Same, with different vane counts on the HP and LP rotors. |
| `geometry_sweep.py` | Compound vane: bore, rotor diameter, displacement, vane count, inlet close and gear per stage, buildable designs only. `--big` for larger bores and 6:1. |
| `inlet_leak_study.py` | Inlet pressure and J/g differences between engines; piston inlet-valve area and vane leak-gap sensitivity. |
| `supply_check.py` | Compares the old imposed decay with the refit and tank mass balance (validated against the hose-only readings). |
| `vane_motor.py`, `engine_layouts.py`, `compound_ported.py` | Physics libraries only (vane geometry and leakage, piston cycle, compound port chain). |

Legacy scripts (old guessed supply: 200 psig, 0.20" orifice, regulator sweeps) and their plots are in
`src/air-motor-sim/legacy/` (see its README). They produced the superseded results in sections 2 to 4 and
still run from inside that folder: `optimize_run.py`, `tank_blowdown.py`, `sweep_80scfm.py`, `thermal_run.py`,
`cutoff_run.py`, `piston_regulated.py`, `compound_vane.py`, `compound_split.py`, and the old full versions of
`vane_motor.py`, `engine_layouts.py` and `compound_ported.py`.

The top of each script lists its guesses. Change them there.
