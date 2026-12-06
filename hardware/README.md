# Two-stage rotary vane hardware

[Open the full assembly STEP](solar-dos-final-assembly.step). The SolidWorks AP203 export includes the high- and low-pressure rotors and vanes, the housing, the gearbox support and shafts, and the dyno-side assembly. The 18-tooth pinion on the air motor meshes with the 90-tooth gear on the dyno shaft for a 5:1 speed reduction.

The two-stage design routes first-stage exhaust to a larger second stage so the same air can do additional work. The drawings below show the CAD and a mounting study. Validate port connections, vane travel, breakaway torque and shaft alignment on the physical assembly.

| CAD view | What it shows |
| --- | --- |
| [Assembled isometric](images/assembly-iso.png) | Full drivetrain and air motor |
| [Assembly section](images/assembly-section.png) | Stage stack and shared shaft |
| [Rotor and ports](images/rotor-and-ports.png) | Radial slots and external port bosses |
| [Rear rotor detail](images/rotor-rear-detail.png) | Slots viewed from the opposite end |
| [Gear train](images/gear-train.png) | Pinion, driven gear and shaft supports |
| [Multi-material fin exterior](images/fin-exterior.png) | External fin geometry |
| [Multi-material fin, transparent outer body](images/fin-transparent.png) | Internal insert profile and outer body |
| [Mounting study](images/mounting-study.png) | Hand-marked side view of possible mounting points |

The team progressed from compliant flaps to rigid sliding vanes and then to all-TPU sliders. The TPU deformed enough to create excess friction. The multi-material fin separates the functions of holding shape and conforming at the seal. The two fin images document that iteration.

[OpenFOAM and modeled boundary inputs](../fw/README.md) cover the earlier compact design study. Pressure containment and loaded electrical power for the exported assembly require bench verification.
