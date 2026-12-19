# Torque & Drag Simulator

A Python torque & drag model for directional wells. It builds the 3D well path from survey data, predicts hookload and torque while tripping and drilling, and checks the drill string for buckling. It comes with physics tests and an interactive dashboard.

![Broomstick chart](figures/broomstick.png)

## Why this matters

In a deviated well the drill string lies on the low side of the hole, so friction adds drag when pulling out and takes weight away when running in. Torque & drag models are used to:

- check the rig can **pull the string out** (hookload vs rig capacity),
- check the pipe can **transmit the torque** (vs make-up torque),
- decide how much **weight on bit** can be applied before the pipe **buckles**,
- spot **stuck-pipe warning signs**: if the real hookload drifts away from the expected "broomstick" curves while tripping, the hole is getting tight.

## What it does

| Module | Method |
|---|---|
| Trajectory | **Minimum Curvature Method**: TVD, North, East and dogleg severity from MD, inclination and azimuth |
| Torque & drag | **Johancsik soft-string model** (SPE 11380, 1984) for pick-up, slack-off, rotating off bottom and drilling with WOB |
| Friction | Separate friction factors for cased and open hole |
| Buckling | **Paslay-Dawson** sinusoidal limit in inclined hole, **Lubinski** critical load in vertical hole, **Chen-Cheatham** helical limit (2√2 × sinusoidal) |
| Broomstick chart | Hookload vs bit depth for a range of friction factors |
| Dashboard | Streamlit: upload your own survey CSV, adjust mud weight, friction, WOB and limits |

## Default case

| | |
|---|---|
| Well type | J-well (build and hold), azimuth 45° |
| Profile | vertical to KOP 2,500 ft, build 3°/100 ft to 60°, tangent to 11,500 ft MD (7,654 ft TVD, 7,017 ft departure) |
| Casing | 9-5/8 in shoe at 8,000 ft MD, then 8-1/2 in open hole |
| String | 5 in 19.5# drill pipe, 600 ft 5 in HWDP, 300 ft 6-1/2 in drill collars |
| Mud / friction | 10.5 ppg, μ = 0.20 cased, 0.30 open hole |

![Trajectory](figures/trajectory.png)

## Key results (bit at TD)

| Load case | Hookload |
|---|---|
| Pick-up | 293 klbf |
| Rotating off bottom | 221 klbf |
| Slack-off | 170 klbf |
| Drilling torque (25 klbf WOB) | 18,200 ft·lbf |

- **Friction costs 72 klbf on the way out.** Pick-up is 72 klbf above the rotating weight, and slack-off is 51 klbf below it.
- **In a 60° tangent the BHA can't supply much weight.** Only cos 60° = half of its weight acts along the hole, so above about **24 klbf WOB** the neutral point moves out of the HWDP into the drill pipe.
- **But the drill pipe doesn't buckle until about 62 klbf WOB.** The low side of the inclined hole supports the pipe, which raises the Paslay-Dawson limit. Drill pipe can run in compression in high-angle wells, which is why this check matters.

![Buckling](figures/buckling.png)

## Physics verification

| Test | Benchmark |
|---|---|
| Vertical survey | TVD = MD, zero departure |
| Build 0 → 90° at 3°/100 ft | TVD gain and departure = R = 18,000 / (π·3) ft, exact to 0.01 ft |
| Build section | DLS = 3.00°/100 ft |
| Vertical well, any friction | hookload = buoyed string weight + block weight |
| Zero friction | zero torque, and pick-up = slack-off = rotating |
| Straight inclined hole | T = wL(cos I ± μ sin I) and torque = μ·wL sin I·r, exact |
| Deviated well | pick-up > rotating > slack-off |
| More friction | wider broomstick |
| Paslay-Dawson | matches the closed-form formula, rises with inclination |

```
python -m pytest -v      →  11 passed
```

## How to run

```bash
pip install -r requirements.txt
python -m pytest -v            # physics checks
streamlit run app.py           # interactive dashboard
python make_figures.py         # regenerate the README figures
```

To use your own well, upload a CSV with columns `md_ft, inc_deg, azi_deg` in the dashboard sidebar.

## Project structure

```
├── app.py                 Streamlit dashboard
├── make_figures.py        README figures
├── data/well_survey.csv   sample directional survey
├── src/
│   ├── trajectory.py      minimum curvature method
│   └── torque_drag.py     soft-string model, buckling, broomstick
└── tests/test_physics.py  physics benchmarks
```

## Limitations

- Soft-string model: ignores pipe stiffness, which matters in high-doglegs and stiff BHAs (a stiff-string model would be the next step).
- Buckling limits are for straight hole; curved-hole limits (e.g. Mitchell, He & Kyllingstad) are not included.
- No hydraulic forces: pressure-area effects, viscous drag from circulating mud.
- Weights and make-up torque are approximate catalogue values.

## Next steps

- [ ] Stiff-string model for high-DLS sections
- [ ] Trajectory optimiser: choose KOP and build rate to minimise torque
- [ ] Combine with the [hydraulics & ECD optimizer](https://github.com/Lkhanthn0401/Drilling-Hydraulics-ECD-Optimizer) into one Mini-DrillPlan app

## Author

Lakshmi Khanthn, Mechanical Engineering, Universiti Teknologi PETRONAS

## License

MIT
