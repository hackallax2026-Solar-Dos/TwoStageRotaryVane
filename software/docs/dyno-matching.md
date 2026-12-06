# Dyno matching for the 30-second blowdown

Prepared by Codex for Parthiv on 2026-12-05. Status is proposed. Power figures below are steady-running simulation results. Startup and production output still need bench measurements.

## Compact compound vane with 2:1 reduction

If a 2:1 reduction is available, start with **22.5 cc/rev HP and 54 cc/rev LP**, six vanes per stage and a **1 hp Baldor at 12 Ω**. The air shaft turns twice per generator turn. Halving displacement roughly preserves intake volume per second at twice the shaft speed, while the reduction multiplies the engine torque delivered to the generator. Shrink both the bore and the active length so the plates have less span to flatten and seal.

| Starting geometry | HP stage | LP stage |
| --- | ---: | ---: |
| Geometric displacement | 22.5 cc/rev | 54 cc/rev |
| Housing bore | 48.0 mm | 64.0 mm |
| Rotor outside diameter | 41.3 mm | 53.8 mm |
| Rotor center offset | 3.36 mm | 5.12 mm |
| Active axial length | 23.3 mm | 27.5 mm |
| Inlet port arc | 30°–95° | 30°–75° |
| Outlet port arc | 205°–325° | 205°–325° |

The active stack is **50.8 mm** versus 65 mm in the direct-drive design. Bores are 20% smaller. Use one ported face per stage and measure port angles from minimum clearance in the direction of rotation. Keep the interstage passage short. With ports scaled down, the modeled inlet and effective transfer areas are about 30 and 27 mm² versus 46 and 43 mm² for direct drive. Check loaded inlet and interstage pressure to identify port or manifold restrictions before changing the displacement.

At 12 Ω and a 30 µm effective leakage gap, the model gives **345 W average / 351 W best 1 s**, with **about 2,000 rpm at the generator**, **4,000 rpm and 1 N·m at the vane shaft**, and about **5.4 A** maximum current. It predicts about **54 psig at the hose end**, **21 psig at the LP inlet**, and **about 2 psig in the LP chamber at exhaust opening**. The smaller plates and shorter leakage paths help at equal clearance in the model. The LP vane tip speed rises from roughly 10 to 16 m/s, so check free vane motion, face rubbing and starts with the reduction installed.

| Effective leakage gap | Direct-drive 45/108 cc, 12 Ω | 2:1, 22.5/54 cc, 12 Ω |
| --- | ---: | ---: |
| 30 µm | 340 W | 345 W |
| 50 µm | 219 W | 242 W |
| 75 µm | 117 W | 147 W |

The comparison holds the one-tank hose fit, port timing, six-vane count and 70% assumed mechanical efficiency constant and uses 96% assumed efficiency for the single reduction. The effective gap represents all modeled leak paths. Use the measured finish and fit to establish the actual clearances. Prioritize low-drag end-face sealing and confirm the pulley or gear alignment under load. The results are steady-running estimates.

### Assembly, port windows and first-fit clearances

[Assembly and port sketch](diagrams/compact-vane-2-to-1.svg). The two face views look from the pulley end. Both rotors turn clockwise in that view. Locate the HP pockets on the rotor-facing side of the front plate and the LP pockets on the LP-facing side of the center plate. The opposite face of the center plate closes the HP stage. Route HP exhaust to LP inlet through a short external passage with about **8–10 mm actual clear bore**. Provide roughly **6 mm clear flow diameter** through added passages to the HP inlet plenum where the fitting allows. Seal static joints outside the working bore and use a shaft bushing or seal at the partition to limit stage-to-stage bypass.

The [OpenFOAM starter](../src/openfoam/compact-vane/README.md) records the complete gas-path dimensions, initial field values, phase convention and SI case setup. Its nominal slider dimensions are **12.00 × 23.27 × 3.00 mm HP** and **18.00 × 27.47 × 3.00 mm LP**, in radial × axial × thickness order. Cut the six **3.08 mm** wide slots through each rotor's active length. Radial slot depths from the finished rotor OD are **12.70 mm HP** and **18.70 mm LP**. Mesh inlet and outlet windows with a **4.0 mm** reference extension from the port plate, then use the measured pocket and drill depths when simulating the actual manifold. The starter uses fixed rotor positions and models port and running gaps. Its flow solves can be used to prepare a moving-rotor study.

| Port | Arc from minimum gap, in direction of rotation | Starting face-window area |
| --- | --- | ---: |
| HP inlet | 30°–95° | 30 mm² |
| HP exhaust to transfer | 205°–325° | 115 mm² |
| LP inlet from transfer | 30°–75° | 28 mm² |
| LP exhaust to atmosphere | 205°–325° | 230 mm² |

These are open areas of curved face windows. The two inlet areas are equivalent to round holes of about 6.1 mm and 6.0 mm diameter respectively. Feed each crescent from a plenum or cross-drilled passage and round and deburr the window within its angular boundaries. The starting outline takes the middle 70% of the available crescent area at each angle. With angle $\theta$ measured about the shaft, bore radius $R$, eccentricity $e$ and tangent-model rotor radius $r=R-e$, the bore intersection distance is $\rho=-e\cos\theta+\sqrt{R^2-e^2\sin^2\theta}$. The sketch uses radii $\sqrt{r^2+f(\rho^2-r^2)}$ for $f=0.15$ and $0.85$. Keep the 65° land from the end of exhaust to the next inlet opening, compared with the 60° vane pitch. Add area radially where the chamber is wider while preserving that land.

The modeled transfer includes the two windows in series and has about 27.3 mm² effective geometric area before applying its discharge coefficient. At the nominal 12 Ω point the calculated pressure drop from HP exhaust to LP inlet is about 6 psi. A 30% reduction in effective transfer area raises it to 12 psi and drops modeled average output from 345 W to 320 W. A 20% increase lowers it to about 4 psi and gives 353 W. The 30/28 mm² inlet windows are a first build target. If the transfer drop is high, retain the angular lands and widen the LP inlet toward 33–34 mm² where it is practical.

The following are **cold first-fit targets for finished surfaces** with supported shafts and similar-metal rotor and housing. Check the entire rotation after tightening the end plates. Actual fits depend on plate flatness, bearing end float, shaft runout, pressure deflection and material temperature.

| Fit | First-build clearance | How to set it |
| --- | ---: | --- |
| Rotor OD to bore at the 0° seal line | 0.06–0.10 mm radial, start at 0.08 mm | At the stated bore and offset, 0.08 mm gives rotor ODs of **41.12 mm HP and 53.60 mm LP**. Recalculate using measured bore and offset. |
| Rotor face to each end plate | 0.05–0.08 mm per face, start with about 0.12 mm total | Use hard shims or a solid shimmed stack and control shaft end float so the rotor cannot use the whole gap on one side. Keep compressed gasket thickness outside this gap-setting stack. |
| Vane flanks to slot walls | 0.06–0.10 mm total | A measured 3.00 mm blade starts in a 3.06–3.10 mm slot. Fit and deburr over the full vane stroke. |
| Vane tip to bore | Spring-biased sliding contact | Use light bias. Start with approximately 12 mm radial blade length for HP and 18 mm for LP, leaving roughly 40% of each blade engaged at full extension. Check retraction depth with the spring fully compressed. |

If using acetal blades, account for axial expansion separately. A 27.5 mm piece of common Delrin grades changes length about 0.09–0.11 mm for a 30 °C change before accounting for metal growth. Leave end travel based on the actual blade material and temperature range. For a printed trial, compare blade/slot coupons across roughly 0.15–0.30 mm of added slot width and finish sealing faces before targeting precision gaps. [Delrin thermal expansion data](https://www.delrin.com/wp-content/uploads/2023/10/Delrin-Design-Guide-Mod-3.pdf#page=34) · [Prusa fit guidance](https://help.prusa3d.com/article/modeling-with-3d-printing-in-mind_164135) · [Radial and axial leakage study](https://www.sciencedirect.com/science/article/pii/S036054421931792X)

Check hand rotation of the bolted assembly with air isolated and the vanes installed. With sections assembled, use a guarded low-pressure air test to check repeatable starts and measure interstage pressure. Use pressure-rated construction for the supply pressure that can reach a stalled motor. The drawing shows the gas path and internal fit targets. Pressure-containing wall and plate thicknesses, fasteners and bearing fits still need design checks.

## Direct-drive compound vane

Use **six sliding vanes per stage**, two eccentric housings on a common shaft, and a direct coupling to the **1 hp Baldor CDP3450**. Feed the high-pressure stage (HP) from the hose, route its exhaust to the low-pressure stage (LP), and exhaust LP to atmosphere. Use one ported end face per stage for the first build. Start with **12 Ω**, made from one 10 Ω and two 1 Ω resistors in series.

| Starting geometry | HP stage | LP stage |
| --- | ---: | ---: |
| Geometric displacement | 45 cc/rev | 108 cc/rev |
| Housing bore | 60.0 mm | 80.0 mm |
| Rotor outside diameter | 51.6 mm | 67.2 mm |
| Rotor center offset | 4.2 mm | 6.4 mm |
| Active axial length | 29.8 mm | 35.2 mm |
| Vanes | 6 | 6 |
| Nominal radial vane travel | 8.4 mm | 12.8 mm |
| Inlet port arc | 30°–95° | 30°–75° |
| Outlet port arc | 205°–325° | 205°–325° |

Measure port angles from the minimum-clearance line in the direction of rotation. The active stack is about 65 mm long before the end plates, bearings and coupling. The model used 3 mm nominal vane thickness and 40% minimum vane length retained in its slot at full extension. That gives about 14 mm minimum radial vane length for HP and 21.3 mm for LP. Size the actual vanes and clearances to the as-built slots and material. Use positive vane bias so they contact the bore at rest. Keep the interstage passage short and check for restriction. The model combines the HP exhaust and LP inlet port areas to about 43 mm² effective geometric area before applying its flow coefficient.

The LP takes more volume per revolution because the same air has expanded and is at lower density. In the nominal 12 Ω calculation the hose feeds HP at about 48 psig, the modeled HP exhaust manifold is around 22 psig, and the LP inlet is about 19 psig. The LP chamber volume grows by about 1.75× between inlet closing and exhaust opening. Applying the ideal relation $P V^{1.4}=\mathrm{constant}$ with absolute pressure, its estimated chamber pressure at opening is about 1 psig above atmosphere. The same calculation predicts about 26 psig in the HP chamber at its exhaust opening versus 22 psig in the HP exhaust manifold. Some pressure is still lost at release and transfer. A replaceable port plate lets the team try earlier LP inlet closure if chamber release pressure is too high, or later closure if it overexpands. [NASA expansion relation](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/compression-and-expansion/)

At a 30 µm effective leakage gap and 70% assumed mechanical efficiency, the 12 Ω case gives **340 W average / 346 W best 1 s**, about **1,970–2,000 rpm**, **1.9 N·m** shaft torque and **5.37 A** maximum current. The 10, 12, 14 and 16 Ω cases give about 334, 340, 342 and 343 W average. Start at 12 Ω to keep rotor speed around 2,000 rpm and leave room for better-than-modeled sealing. Six vanes were within about 2 W of eight in a matched single-face comparison using 105° HP and 85° LP inlet closure and the study's friction assumptions.

At 12 Ω, changing the effective leakage gap from 30 to 50 to 75 µm changes the prediction from roughly 340 to 219 to 117 W at 70% mechanical efficiency. At 55% mechanical efficiency and 30 µm the model gives about 254 W. Effective gap is a model input for the combined leak paths. It can be estimated by testing the assembly. For reliable operation, prioritize end-face sealing, free vane travel, and alignment. With the air isolated, verify free rotation and breakaway across shaft positions. Use the event's pressure-rated and guarded setup and confirm repeatable starts at low supply pressure before a full run. Record loaded hose-end and interstage pressure, generator rpm and resistor voltage. [Starting torque varies with rotor position](https://www.atlascopco.com/en-us/itba/industry-solutions/Airmotors/technicalguide/performance)

The direct-drive sweep used the measured-regulated hose fit and the compound model at [95e0093](https://github.com/hackallax2026-Solar-Dos/agent_workspace/commit/95e009338a389e25a63a5bee6c0ad2c9c09f3042), with six and eight vanes, 16–120 cc HP displacement, 1.8–3.0 LP/HP ratios, alternate inlet cutoff and port-face counts, and both Baldor generators. The selected geometry was rerun with a converged torque balance. Dimensions describe the gas-path layout. Fits, pressure-containing construction, startup torque and actual electrical output require bench verification.

## Vane primary, turbine backup

Team choice recorded by Codex for Parthiv on 2026-12-05. The generator, gearing and load pairings below are proposals. The calculations use the one-tank regulated supply in the next section.

- **Single-stage starting point:** Six vanes, about 16 cc/rev, a 44 mm bore, 37.8 mm rotor OD, 3.1 mm offset and 19.7 mm active length. At the same bore and offset, a 20 cc rotor needs 24.6 mm active length. Test the Baldor CDP3450 with 4:1 reduction and 12 Ω first. The 30 µm effective-gap model produces 316 W average, 321 W best 1 s and 1,931 rpm (about 7,720 rpm at the vane shaft). At 5:1 and 12 Ω it gives 329 W average, 335 W best 1 s and 1,972 generator rpm (about 9,860 rotor rpm). Share the 4:1 drive with the compound design if it is easier to build and verify.
- **Compound starting point:** The existing 16/44 cc two-stage design with the 1 hp Baldor and 4:1 reduction gives 389 W average at 10 Ω and 392 W at 8 Ω with a 30 µm effective gap. Start at 10 Ω and compare 8 Ω. The latter point is about 1,790 rpm and 2.47 N·m at the generator and about 7,150 rpm at the vane shaft. The 2 hp Baldor at 5:1 and 20 Ω gives 379 W average under the same gap assumption.
- **Turbine starting point:** Use one tangential jet and a changeable throat. For a single converging nozzle with assumed discharge coefficient 0.8, 3.0, 3.5 and 4.0 mm throat diameters correspond to model start points of roughly 77, 62 and 49 psig immediately upstream of the nozzle and 8.4, 9.6 and 10.3 g/s respectively. A 3.5 mm throat is a flow-matching starting point. Choose rotor size and reduction from the measured loaded speed, with a verified rotor speed limit. As a low-drag first dyno, the 24 V Pittman at 8 Ω gives 37 W and 0.15 N·m required at 2,950 rpm. For a stronger turbine, the 1 hp Baldor at 33 Ω gives 106 W at 1,800 rpm if the turbine and gearing can supply 0.79 N·m at the generator shaft.

| Effective leak-gap assumption | Single, 16 cc, 5:1, 12 Ω | Compound, 16/44 cc, 4:1, 8 Ω |
| --- | ---: | ---: |
| 7.5 µm | | 494 W |
| 15 µm | | 458 W |
| 30 µm | 329 W | 392 W |
| 75 µm | 182 W | 233 W |
| 150 µm | 54 W | 81 W |

Values are modeled 30-second electrical averages for the stated fixed pairings. The effective gap is a lumped leakage parameter, including end-face paths. It is not a fabrication tolerance. The single-stage comparison used one port face, 70% assumed mechanical efficiency, and a 30–90° inlet and 210–330° outlet relative to the modeled seal line. At 30 µm, porting both faces raises the modeled 5:1 single-stage result from 329 W to 340 W. The team’s two-dimensional CFD leaves end-face leakage unverified, so test whether the faces seal and the vanes slide freely before spending fabrication time on a second stage.

In the same hose model, maximizing the ideal adiabatic expansion work over motor-inlet pressure gives about **1.05 kW average of ideal air power**, near **60 psig at the engine and 9.7–10 g/s**. The estimate uses $P_\mathrm{air}=\dot m c_p T[1-(P_\mathrm{amb}/P_\mathrm{in})^{(\gamma-1)/\gamma}]$, absolute pressure for the ratio, and tank mass balance over the 30 seconds. It assumes an ideal expander, no added heat and instantaneous load matching. It is not an electrical prediction. A one-day vane target of about **200–300 W average (6–9 kJ)** is a planning estimate. **300–400 W** would be a strong result, and **450–500 W** is the tight-sealing compound model's stretch case. For the simple turbine, **20–50 W** is a useful backup milestone while learning its loaded curve. [NASA turbine work equation](https://www.grc.nasa.gov/WWW/K-12/BGP/powtrbth.html)

For each build, log generator rpm, pressure at the engine inlet and voltage across the resistor. Use $I=V_L/R_L$ and average the samples of $P_L=V_L^2/R_L$. Test several loads with the same starting tank pressure. Hold the generator within its verified speed/current limits. The event lists 9.7 A continuous for the 1 hp Baldor. A reduction of $G$ targets $n_\mathrm{generator}=n_\mathrm{engine}/G$, with a generator shaft torque requirement referred to the air-engine shaft of $T_g/(\eta_\mathrm{drive}G)$. Choose the ratio from loaded rpm and torque.

## Updated supply and piston comparison

The organizer clarification supplied with IMG_3170.mov specifies one ~200 psig charge, a 120 psig regulator setting, and a 25 ft, nominal 1/4 in polyurethane hose with a 1/4 NPT connection. The label photo confirms a nominal 15 US gal receiver. The upper gauge in the video is labeled **Tank**. The lower gauge is the regulated output. The air noise starts around video time 2.6 s. Approximate readings are by eye, with about ±5 psi reading uncertainty. The regulated gauge is around 115–120 psig most of the run and falls toward tank pressure near the end.

| Seconds after opening | 0 | 5.4 | 9.4 | 13.4 | 17.4 | 21.4 | 25.4 | 29.4 | 31.5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Tank psig | 198 | 181 | 169 | 155 | 144 | 134 | 124 | 115 | 109 |

For the 30 s endpoint, use about 113 psig by interpolation. Assume a compressor-off blowdown, room-temperature air at 294 K at the start, and a polytropic relation $P/P_0=(m/m_0)^n$. With $V=0.05678\,\mathrm{m^3}$, $R=287.05\,\mathrm{J/(kg\,K)}$, and **absolute** pressure, $m_0=P_0V/(RT_0)$ gives 0.986 kg at the start. At $n=1.2$, the inferred discharge is about 0.34 kg in 30 s, or 11.4 g/s. Isothermal and adiabatic endpoints imply approximately 13.1 and 10.0 g/s. Use about 11–12 g/s (19–21 SCFM referenced to 1 atm and 15 °C) for the open-hose central estimate. The 5 SCFM rating on the pump applies when it is running at the stated test condition. [Ideal gas equation](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/equation-of-state/)

The loaded rerun uses the same engine models and starts the tank at 198 psig. It solves the hose/engine flow balance with a hose inlet of $\min(P_\mathrm{tank},P_\mathrm{regulated})$, a 116 psig effective cap while flowing, and a separate fitted hose-loss coefficient, $K=67.9$ at $n=1.2$. The open-hose tank pressure fit has 1.9 psi RMS error and yields 11.7 g/s over 30 s. Refitting at the isothermal and adiabatic limits yields 13.5 and 10.3 g/s. The fit is based on a discharge to atmosphere. The pressure-flow relationship with an engine attached is modeled.

### Hose-end pressure and flow over 30 seconds

The open hose discharges to ambient. The tank and regulator pressures in the open-hose columns are upstream of it. The nozzle and vane pressures are at the hose end immediately upstream of each load. Readings in this table come from the central fit at $n=1.2$. Allow for gauge-reading error, cooling uncertainty and the unknown actual load resistance to air flow.

The [30-second CSV](../data/hose-blowdown-30s.csv) gives one timestamp and three pairs of pressure and mass-flow columns. Samples run from 0.00 to 30.00 s after the valve opens, at 0.05 s spacing. Pressure is gauge psi, and flow is g/s. The open case uses ambient receiving pressure. The turbine case is a 3.5 mm nozzle at discharge coefficient 0.8. The vane case reproduces the plotted **16 cc single-stage vane with a 4:1 reduction, 1 hp Baldor and 12 Ω**. The vane solver ran at 0.25 s, interpolated here to 0.05 s with its final sample held from 29.75 to 30.00 s. All cases omit the valve-opening and shaft-acceleration transients.

For an absolute-pressure boundary in Pa, multiply the sum of gauge pressure and 14.696 psi by 6,894.757. Divide g/s by 1,000 for kg/s. Use one load case per simulation. Set either pressure or flow as the inlet boundary and use the other column to compare with the solver output. For a different load, solve its operating point against the fitted hose model.

| Time | Open tank | Open regulator | Open flow | Hose end with 3.5 mm nozzle | Nozzle flow | Hose end with 16 cc vane, 4:1 and 12 Ω | Vane flow |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 s | 198 psig | 116 psig | 11.5 g/s | 62 psig | 9.6 g/s | 51 psig | 10.2 g/s |
| 10 s | 168 psig | 116 psig | 11.6 g/s | 62 psig | 9.7 g/s | 50 psig | 10.3 g/s |
| 20 s | 139 psig | 116 psig | 11.8 g/s | 62 psig | 9.8 g/s | 50 psig | 10.5 g/s |
| 30 s | 111 psig | 111 psig | 11.5 g/s | 62 psig | 9.9 g/s | 50 psig | 10.6 g/s |

The central model predicts a mild rise in mass flow as the air cools during regulation. The open-hose flow falls again after about 28 s, when tank pressure falls below the modeled 116 psig regulator cap. The nozzle and vane draw less air and the tank retains enough pressure to hold regulation through the 30 s.

### Piston model results

| Setup | 121 psig tank average | Regulated run average / best 1 s | Max current | Max generator rpm |
| --- | ---: | ---: | ---: | ---: |
| 150 cc piston, 1 hp Baldor, direct, 5 Ω | 263 W | 482 / 490 W | 9.91 A | 1,614 |
| 150 cc piston, 1 hp Baldor, direct, 6 Ω | 260 W | 482 / 491 W | 9.05 A | 1,746 |
| 150 cc piston, 1 hp Baldor, direct, 8 Ω | 250 W | 475 / 484 W | 7.78 A | 1,969 |
| 150 cc piston, 2 hp Baldor, direct, 20 Ω | 261 W | 477 / 485 W | 4.93 A | 1,414 |
| 16/44 cc vane, 1 hp Baldor, 4:1 reduction, 8 Ω | 178 W | 392 / 399 W | 7.06 A | 1,787 |

The piston comparison favored 150 cc at 40% cutoff direct to the 1 hp Baldor with 8 Ω. Make 8 Ω from two 10 Ω resistors in parallel plus three 1 Ω in series. The model puts this at about 1,925–1,970 rpm and 2.64–2.69 N·m running torque at the generator. The modeled piston inlet is 42–43 psig at roughly 10.8 g/s mean even with the upstream regulator near 116 psig. At 5 Ω this nominal run exceeds the generator's 9.7 A continuous current. The 2 hp unit at 20 Ω (two 10 Ω in series) gives nearly the same power with generous current headroom and higher running torque demand, about 3.8 N·m.

Refitting across $n=1.0$–$1.4$ gives roughly 395–588 W for the 1 hp piston at 8 Ω and 403–579 W for the 2 hp at 20 Ω. With $n=1.2$ held fixed and the flowing cap swept from 112 to 120 psig, the first pairing gives 471–478 W and the second 471–484 W. The range covers supply-model sensitivity alone. Prototype losses, valve timing, breakaway, and physical spin-up can move actual output. The compound vane at 8 Ω remains a fallback at about 392 W nominal, with a modeled top engine speed near 7,150 rpm.

A size check from 75 to 300 cc and 30% to 70% cutoff, with discrete ratios and loads, favored 125 cc at 30% cutoff and 10 Ω for the 1 hp Baldor (496 W average). The current 150 cc concept at 30% cutoff and 8 Ω was within 3 W (493 W), so keep size in that range and test adjustable cutoff before redesigning hardware. The turbine still needs a measured loaded curve. Record tank pressure, pressure immediately at the engine inlet, rpm, and resistor voltage on the same timeline.

## Earlier 121 psig tank comparison

Under the earlier supply assumption, the model suggested a 150 cc piston at 40% cutoff directly coupled to the 1 hp Baldor CDP3450 at 5 Ω, with the 2 hp CDP3590 at 12 Ω for comparison. The 1 hp unit has lower listed running drag, 0.22 versus 0.48 N·m. Measure breakaway for both.

| Air engine | Generator | Engine rpm / generator rpm | Load | Average / best 1 s | Max generator current | Max generator rpm |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Piston | Baldor 1 hp | 1 | 5 Ω | 263 / 357 W | 8.49 A | 1,383 |
| Piston | Baldor 1 hp | 1 | 6 Ω | 260 / 354 W | 7.71 A | 1,488 |
| Piston | Baldor 2 hp | 1 | 12 Ω | 267 / 360 W | 5.50 A | 962 |
| Compound vane, 16/44 cc | Baldor 1 hp | 4 | 6 Ω | 179 / 264 W | 6.67 A | 1,287 |
| Compound vane, 16/44 cc | Baldor 2 hp | 5 | 16 Ω | 171 / 256 W | 4.02 A | 928 |

The 1 hp piston case at 4 Ω gives only about 1.5 W more average than 5 Ω and uses 9.49 A of the event sheet's 9.7 A continuous figure. The bank can make 5 Ω from two 10 Ω resistors in parallel, 6 Ω by adding one 1 Ω in series, 12 Ω from a 10 Ω plus two 1 Ω in series, and 16 Ω from a 10 Ω plus six 1 Ω in series. For the 1 hp vane pairing, the modeled maximum engine speed is about 5,150 rpm.

The earlier modeled piston runs for about 910–1,380 rpm and 2.1–2.9 N·m at the 1 hp generator shaft, or about 700–960 rpm and 3.2–4.2 N·m with the 2 hp unit. For a turbine, measure loaded torque versus speed and air consumption at the hose, then choose a ratio to reach the generator operating range.

## How to choose a load

The rated power and rpm describe an operating point when the machine is powered as a motor. On the dyno, use $E=k_n n$, $I=E/(R_w+R_L)$, $P_L=I^2R_L$, and $T_g \approx T_{\mathrm{drag}}+k_t I$, with the voltage constant $k_n$ in V/rpm. These estimates neglect additional brush voltage drop and assume constant running drag. A smaller $R_L$ steepens the generator's torque demand versus rpm. The operating point is where the geared generator load and air-engine torque meet. Evaluate that point throughout the blowdown and score the voltage trace using $V_L^2/R_L$. Match the load to the engine, and check current, speed, and per-resistor dissipation. At $R_L=R_w$, half of the electrical power is lost in the winding even at fixed speed.

For example, 250 W into 5 Ω needs 7.07 A. The 1 hp Baldor requires approximately 1,150 rpm and 2.47 N·m to supply that point. The 2 hp Baldor can deliver 250 W into 12 Ω at roughly 800 rpm and 3.59 N·m. At the event sheet's rated speeds and continuous currents, the winding-only upper bounds for the two Pittmans are about 39 and 46 W into an optimally chosen resistor. Their lower listed drag makes them useful for a lower-power test.

## Startup and sizing

- With air isolated, pull tangentially on a known-radius lever with a spring scale or force gauge. The breakaway torque is $T_{\mathrm{break}}=F r$. Repeat across starting angles for the engine, generator, and assembled drivetrain, and record the maximum. Then verify air starts at the same angles and the pressures you expect to encounter. The pressurized starts capture pressure-dependent seal drag and valve timing. Record spin-up time with the chosen load connected.
- A stationary generator feeding a passive resistor has zero steady electromagnetic braking torque. Breakaway still includes the brushes, bearings, seals, drivetrain and angular torque detents. Once moving, net torque sets acceleration through $J_{\mathrm{eq}}\alpha$. Generator inertia referred to the engine shaft is $J_g/G^2$ for $G=n_{\mathrm{engine}}/n_{\mathrm{gen}}$. Keep gearbox and flywheel inertia in the same budget.
- A single-cylinder crank can have zero effective moment arm at dead center. If the piston has a start-angle gap, verify that a repeatable start position is allowed or address it with phased cylinders. A flywheel helps carry a moving crank through low-torque portions of the cycle and adds inertia during startup. Vane starting torque can also vary with rotor position. [Atlas Copco vane motor performance guide](https://www.atlascopco.com/en-us/itba/industry-solutions/Airmotors/technicalguide/performance)
- For piston and vane, size by admitted volume per revolution and work per revolution at the available inlet pressure. For a given inlet volumetric flow, more displacement trades speed for torque. Too much air demand pulls down inlet pressure or drains the tank early. Contact drag, leakage and valve or port restrictions can dominate the effect of size. Measure inlet pressure under load and log rpm and resistor voltage on the same 30-second runs.

## Model and evidence

- Inputs use the event sheet's motor constants, resistor values, and rated speeds as screening ceilings. The latter are a conservative modeling choice. Confirm operating and measurement limits for the actual dyno hardware. ABB's CDP3590 performance sheet gives 68.3 V/krpm versus the event sheet's 71.5 V/krpm. Substituting the ABB value and the corresponding SI torque constant changes the modeled 12 Ω piston average from 267.4 to 266.6 W, with modeled peak speed rising from 962 to 1,005 rpm. [ABB CDP3590 performance sheet](https://www.baldor.com/api/products/CDP3590/infopacket#page=6) · [maxon generator equations](https://support.maxongroup.com/hc/en-us/articles/360004496254-maxon-Motors-as-Generators)
- The comparison uses the team study at [95e0093](https://github.com/hackallax2026-Solar-Dos/agent_workspace/commit/95e009338a389e25a63a5bee6c0ad2c9c09f3042). It uses one 15 gal tank starting at 121 psig and the fit to the open-hose blowdown. Flow in the open-hose test was estimated from tank gauge readings at about 13 g/s early and 7 g/s late. Motor inlet pressure and flow depend on the load. [Corrected hose test](https://github.com/hackallax2026-Solar-Dos/agent_workspace/blob/95e009338a389e25a63a5bee6c0ad2c9c09f3042/docs/tests/hose-blowdown-01.md)
- The piston sweep kept the baseline cycle and mechanical efficiency, balanced hose flow against piston demand at the steady torque intersection, updated tank mass at each time step, and evaluated the same 30-second average and moving one-second peak. The 12 Ω Baldor 2 hp case reproduces the team's rounded reference values. The vane sweep kept the 8+8 vane reference geometry and ran the team's compound model with each generator. It used a 0.03 mm assumed gap, fixed engine geometry, discrete resistor values, and the study's assumed gear efficiencies. The models omit breakaway, physical acceleration, and the piston's cycle-by-cycle torque ripple. Reported peaks are modeled moving averages, so use logged bench peaks for the final comparison.
