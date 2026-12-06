# Legacy scripts (old supply, superseded)

These used the early GUESSED supply: 15 gal tank charged to 200 psig, hose + quick-disconnect as a
0.20" equivalent orifice, and a regulator set-point sweep. The hose test on 2026-12-05 showed the
real supply is 121 psig at the start, regulator fixed wide open, 25 ft 1/4" hose (about 10 -> 6 g/s),
so every number these produce is optimistic by roughly 4x. Kept for history only.

They still run from inside this folder (`cd legacy && python3 vane_motor.py`), but use the scripts
in the parent folder for anything current: supply.py, real_supply.py, compound_fast.py,
inlet_leak_study.py.
