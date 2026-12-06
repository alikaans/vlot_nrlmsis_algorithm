# VLEO orbit maintenance with Python and NRLMSIS 2.1

This project compares periodic control, hysteresis, and predictive hysteresis on a nominal 300 km orbit under the same historical space weather conditions. RQ1 targets a return to the reference semimajor axis at the end of day 37. RQ2 targets an offset of +950 m. The simulation uses NRLMSIS 2.1 and the historical GFZ indices included in the package. It runs without MATLAB.

## Getting started

Use Python 3.11 or later. This release was checked with Python 3.12. Extract the ZIP and run the commands from the `VLEO_Python` directory. Installing dependencies requires internet access. The simulation runs offline with the supplied weather data.

```sh
python -m venv .venv
```

Windows PowerShell

```powershell
.venv\Scripts\python.exe -m pip install -r docs/requirements.txt
.venv\Scripts\python.exe run.py pilot
```

Linux and macOS

```sh
.venv/bin/python -m pip install -r docs/requirements.txt
.venv/bin/python run.py pilot
```

Use the virtual environment's Python executable for the commands below.

| Command | Purpose |
|---|---|
| `python run.py pilot` | Six mission and strategy combinations in the May 2024 window with a mass of 35.6 kg and 80% power availability |
| `python run.py full --jobs 5` | Run the full study with five historical windows and 270 runs. Adjust the number of workers to suit your hardware |
| `python run.py full --window solarMinimum` | Run all 54 cases for one historical window |
| `python run.py single --rq RQ2 --policy predictiveHysteresis --window may2024Storm --mass 35.6 --power-fraction 0.8 --trace` | Run one case and save every integration node |
| `python -m scripts.verify` | Check analytical dynamics, geometry, ap history, and actuator behavior |
| `python -m scripts.verify --refine data/results/stormCheck.csv` | Compare baseline and finer discretizations for the May 2024 storm |

New studies create a unique directory under `data/results/` by default. Set `--output` to choose a new output directory. The archive includes the full study results in `data/results/historicalStudy/`. Use `--config` and `--weather` to supply different configuration and index files. Each historical window uses a single NRLMSIS table shared by all strategies. Building those tables accounts for a substantial part of the runtime.

Open [the orbit track index](../data/results/orbitTracks/index.html) after extracting the ZIP. It lists atmospheric conditions for five windows and links to the English plot and CSV for each of the 270 runs. See [orbitTracks.md](orbitTracks.md) for instructions to regenerate the index and tracks.

## Project files

| Path | Purpose |
|---|---|
| `run.py` | Entry point for single, pilot, and full studies |
| `scripts/spaceWeather.py` | UTC timestamps, F10.7, centered 81-day means, and ap history |
| `scripts/atmosphere.py` | WGS84 geodetic conversion, NRLMSIS 2.1, and orbit-averaged drag |
| `scripts/propulsion.py` | Power windows, actuator modes, and applied thrust |
| `scripts/control.py` | Three control strategies and their shared settlement procedure |
| `scripts/simulation.py` | RK4 propagation, mass, energy, and mission qualification |
| `scripts/study.py` | Configuration, paired study matrix, and CSV output |
| `scripts/prepareWeather.py` | Extract historical indices from the GFZ text archive |
| `scripts/verify.py` | Analytical and numerical model checks |
| `scripts/exportTracks.py` | Generate per-run plots, tables, and the atmospheric results index |
| `data/config.toml` | Orbit, spacecraft, mission, control, and study settings |
| `data/gfzHistorical.csv` | Historical observed indices, including dates needed for history and averaging |
| `docs/theory.md` | Equations, assumptions, and references |
| `docs/experiments.md` | Study design, data provenance, and interpretation of results |

## Study outputs

| File | Contents |
|---|---|
| `runs.csv` | Outcome, errors, violations, propellant, energy, and status for every run |
| `summary.csv` | Counts by research question and strategy, plus mean propellant and energy in common successful blocks |
| `paired.csv` | Pairwise success differences for the same window, mass, power availability, and research question. Single-strategy runs omit this file |
| `atmosphere.csv` | Orbit-averaged density distribution, temperature range, and activity indices at the nominal 300 km reference orbit |
| `metadata.json` | Configuration, model versions, weather file checksum, and run count |
| `trace.csv` | Optional single-run trace. Thrust, power, and drag refer to the preceding step |
| `performance.png` | English charts for mission success, mean propellant, and mean energy |

All timestamps use UTC. The dynamics use SI units. NRLMSIS receives altitude in kilometers and geographic angles in degrees.
