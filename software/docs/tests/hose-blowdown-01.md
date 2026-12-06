# Compressed Air Supply: Hose-Only Blowdown ṁ Estimate

> **Correction (2026-12-05, frame-by-frame video read, confirmed by Advait):** tank starts at ~121 psig, not ~198. ~100 psig at 5 s after opening, ~80 at 17 s, ~62 at 30 s. Regulated gauge within 0-5 psi of tank (regulator wide open, fixed, not adjustable). Flow ~13 g/s falling to ~7 g/s, ~0.13" equivalent orifice. The readings and mass numbers below are superseded.

**Result: ṁ ≈ 14 g/s (range 12 to 16 g/s), about 25 SCFM (21 to 28), hose discharging to atmosphere.** Flow is not constant; it falls about 40% over the run.

## Setup
- DeWalt 15 gal tank, charged to ~200 psig
- Regulated to 120 psig (setpoint)
- 25 ft Husky/Interstate 1/4" polyurethane hose (rated 200 to 300 psi)
- Motor connection: 1/4" NPT
- Test: ~34 s video, hose only, open to atmosphere

## Tank Gauge Readings (by eye, ±5 psi)

| t (s) | 6 | 10 | 14 | 18 | 22 | 26 | 30 | 33.5 |
|---|---|---|---|---|---|---|---|---|
| P_tank (psig) | ~198 | ~180 | ~165 | ~148 | ~135 | ~118 | ~107 | ~100 |

- Valve opens at t ≈ 5 to 6 s
- Average decay ≈ 3.5 psi/s; early (6 to 16 s) ≈ 4.3 psi/s; late (24 to 33.5 s) ≈ 2.5 psi/s
- Regulated gauge droops to ~100 to 110 psig under flow (does not hold 120). Near the setpoint the regulator is wide open and flow tracks tank pressure.

## Method
Tank as a control volume: ṁ = (V / nRT) · dP/dt

- V = 15 gal = 0.0568 m³ (nominal, from label)
- R = 287 J/kg·K, T₀ ≈ 293 K
- n = polytropic exponent (unknown; bracketed)

| Case | Δm over 27.5 s | ṁ |
|---|---|---|
| Isothermal (n = 1), upper bound | 0.43 kg | 15.7 g/s |
| Adiabatic (n = 1.4), lower bound | 0.99 → 0.66 kg (gas cools to ~245 K) | 12.1 g/s |
| Best estimate (n ≈ 1.2 to 1.3) | | ~14 g/s |

Isothermal early rate ≈ 20 g/s, late rate ≈ 12 g/s.

## Fanno Flow Check
- 1/4" ID, 25 ft → L/D ≈ 1200
- Re ≈ 190k → f ≈ 0.016 → fL/D ≈ 19
- Choked exit requires inlet Mach ≈ 0.17
- At ~115 psig inlet: ṁ ≈ 18 to 20 g/s before coupler, ball valve, and tee losses
- Consistent with measurement. Hose friction and fittings set the flow; a bare 1/4" orifice would give ~70 g/s.

## Caveats
1. **Upper bound for the motor.** The motor adds downstream restriction, so real flow will be lower. Repeat the test with the motor attached to get its flow coefficient.
2. **Run time at 120 psi is short.** Usable mass from 200 to 120 psig ≈ 0.37 kg (isothermal), so ~25 to 30 s at ~14 g/s.
3. **Compressor may have been running.** If the pump kicked on (5.0 SCFM @ 90 psi ≈ 2.8 g/s), true hose ṁ is ~3 g/s higher.
4. **Confirm hose ID.** Assumed 1/4" ID. If 1/4" is the OD, bore ≈ 0.17": flow area drops by more than half and friction rises.
5. **Temperature.** Adiabatic case cools air to ~245 K; check motor seals and lubrication if temperature-sensitive.

## To Tighten the Estimate
Log regulated-side pressure with a digital transducer (or a phone held fixed and square to the gauge) and tank temperature with a thermocouple in the drain port. Simultaneous P and T removes the uncertainty in n and gives the actual motor supply pressure.
