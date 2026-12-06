# Simulations

[Compact vane OpenFOAM starter](openfoam/compact-vane/README.md) generates separate high- and low-pressure stage cases for the reference 2:1 design. The cases use a fixed rotor position and support port and clearance studies. The final 5:1 assembly in [hardware](../hardware/README.md) requires new fluid domains and validation.

[Modeled 30-second hose data](data/hose-blowdown-30s.csv) uses seconds from valve opening, gauge pressure in psi and mass flow in grams per second. The three configurations are the open hose, a 3.5 mm turbine nozzle, and an earlier 16 cc single-stage vane model. Flow for the open hose is inferred from the tank blowdown. Loaded pressures and flow come from the model. Use one configuration at a time and check the pressure plane before prescribing a boundary.

Source model and assumptions are in the [team's dyno study](https://github.com/hackallax2026-Solar-Dos/agent_workspace/blob/3e9498eadf5e4e6f19d02950592d5db2de7d4942/docs/dyno-matching.md#30-second-hose-boundary-condition).

The [full validation pipeline](https://github.com/hackallax2026-Solar-Dos/TwoStageRotaryVane/blob/25f885eca4c94e55e52cd74e4c60a125c55608ea/software/README.md) is on the separate software branch. It includes the 30-second design sweeps, moving-mesh stage comparison, solver checks and plotted results.
