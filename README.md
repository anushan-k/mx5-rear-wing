# Track Day Rear Wing for a Mazda MX-5 (NC)

A design study of a rear wing: a downforce target from a lap time model, airflow simulation, end plates, mounts reduced in mass and checked by FEA, and manufacturing drawings. Nothing has been built or load tested.

![Rendering](images/2_front_quarter.png)

## Full Assembly
![SolidWorks assembly](images/assembly.png)

The whole wing with its end plates, uprights, brackets, braces and fasteners is in `cad/assembly/`. Open `mx5_rear_wing_assembly.SLDASM` in SolidWorks, or `mx5_rear_wing_assembly.STEP` in any CAD program. Parts are fixed in place rather than mated. Fasteners and rod ends are simplified, without threads.

## Main Results
| | |
|---|---|
| Downforce, wing alone, 105 km/h | about 223 N |
| Two axle lap model | the wing only saves time if the car is short of rear grip by more than about 2% |
| Upright | two 6 mm plates of 6082-T6, 2.25 kg |
| FEA deflection / stress | 1.1 mm / 35 MPa |
| First natural frequency / buckling factor | 33.6 Hz / 27 (brace and joints treated as rigid) |

## What to Read
- [`report/MX-5 Rear Wing Report.pdf`](report/MX-5%20Rear%20Wing%20Report.pdf)
- [`report/MX-5 Rear Wing Engineering Pack.pdf`](report/MX-5%20Rear%20Wing%20Engineering%20Pack.pdf): requirements, failure analysis, costs, assembly, tolerance stack-up
- [`report/MX-5 Rear Wing Summary.pdf`](report/MX-5%20Rear%20Wing%20Summary.pdf): one page in plain English
- [`report/MX-5 Rear Wing Test Plan.pdf`](report/MX-5%20Rear%20Wing%20Test%20Plan.pdf): a bench test that has not been carried out
- [`report/MX-5 Rear Wing Manufacturing Plan.pdf`](report/MX-5%20Rear%20Wing%20Manufacturing%20Plan.pdf): processes, process FMEA, control plan, inspection sheet
- `drawings/`: assembly drawing, part drawings and drill jig
- `testing/`: MATLAB script for comparing test readings with predictions (needs real readings, none exist yet)
- `cad/`: STEP and SolidWorks parts, with the full assembly in `cad/assembly/`
- `analysis/`: lap time (MATLAB), lifting line, wing structure and bolt calculations

## Limits
The car was not available, so its dimensions and structure are assumed. Wing forces come from clean air; a two dimensional run with the car shows that the real angle of the flow differs. The chassis bracket must be redesigned after measuring a car.

Tools: Ansys (Fluent, Mechanical) student edition, SolidWorks educational edition, MATLAB, Blender, Granta EduPack.
