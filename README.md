# VLEO Orbit Maintenance with NRLMSIS 2.1

This Python simulator compares periodic control, hysteresis, and predictive hysteresis on a nominal 300 km very low Earth orbit (VLEO). It uses observed space-weather indices from five historical windows to estimate atmospheric drag with NRLMSIS 2.1. The study measures whether each controller keeps the orbit within its service band, reaches the terminal target, and respects propulsion and power constraints.

[Quick start](#quick-start) · [How the simulation works](#how-the-simulation-works) · [Historical results](#historical-study-and-results) · [Project map](#project-map)

## Quick start

Use Python 3.11 or newer. The setup below uses NumPy 2.3.5 and pymsis 0.12.0 and was checked with Python 3.12. Installing the packages requires internet access. The simulator then runs offline with the bundled weather data.

Run these commands from the folder containing `run.py`.

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r docs/requirements.txt
.\.venv\Scripts\python.exe run.py pilot
```

**Linux and macOS**

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r docs/requirements.txt
python run.py pilot
```

Use the virtual environment's Python executable for the remaining examples.

## Run a study

```bash
python run.py pilot
python run.py full --jobs 5 --output data/results/reproduced
python run.py full --window solarMinimum
python run.py single --window may2024Storm --rq RQ2 --policy predictiveHysteresis --mass 35.6 --power-fraction 0.8 --trace
```

| Mode | What it runs |
| --- | --- |
| `pilot` | Both terminal targets and all three strategies for one window, 35.6 kg, and 80% power availability. The default window is `may2024Storm`. |
| `full` | The complete 270-run study. Add `--window` to run the 54 cases for one window. `--jobs` sets the maximum number of windows processed in parallel. |
| `single` | One case. Defaults to the pilot window, mass, and power fraction with `RQ1` and `hysteresis`. Use `--trace` to write each integration node to `trace.csv`. |

Without `--output`, each invocation creates a new folder such as `data/results/pilot-<id>/`. Supply a fresh directory path when using `--output`. Pass `--config` or `--weather` to select a different TOML file or GFZ CSV. Use `python run.py --help` for the full list of options.

Even a single case builds the full atmosphere table for its window. The runner prints its first progress line once the selected window has finished.

## How the simulation works

### Mission and success criteria

The simulator tracks the mean semimajor-axis offset $\Delta a = a-a_0$, where $a_0$ is Earth's reference radius plus 300 km. Each run starts at $\Delta a=0$ m with a circular orbit, a 51.6° inclination, and a 0° right ascension of the ascending node (RAAN). The selected policy controls the first 30 days. All policies use the same settlement controller for the final seven days.

| Criterion | Requirement |
| --- | --- |
| Service band | Keep the offset within ±1,000 m at every integration node through the end of day 37. |
| Terminal accuracy | Finish within 10 m of **0 m** in RQ1 or **+950 m** in RQ2. |
| Resources | Complete the run with zero power faults and minimum-burn aborts. Keep the difference between the integrated propellant use and the spacecraft's mass loss below 1e-8 kg. |

A run qualifies when it meets all three criteria.

### From space weather to orbital drag

```mermaid
flowchart TD
    Weather["GFZ space weather"] --> Atmosphere["NRLMSIS drag table"]
    Config["TOML configuration"] --> Atmosphere
    Config --> Control["Main or settlement controller"]
    Atmosphere --> Control
    Atmosphere --> Integrator["Mean-orbit RK4 integrator"]
    Control --> Actuator["Power and propulsion model"]
    Actuator --> Integrator
    Integrator -->|"Next offset and mass"| Control
    Integrator --> Output["Run metrics and optional trace"]
```

1. **Read the GFZ observations.** Each UTC day uses the previous day's observed F10.7 flux, the centered 81-day F10.7 mean, daily Ap, and a three-hour ap history extending across midnight.
2. **Build one drag table per historical window.** Every 300 s, the model samples 24 equally spaced points around the circular orbit at each nominal altitude from 200 to 400 km in 5 km increments. It converts the points to WGS84 geodetic coordinates, evaluates NRLMSIS 2.1 in geomagnetic storm mode, and averages the along-track drag from the co-rotating atmosphere. Drag uses a fixed coefficient of 2.2 and a reference area of 0.04 m².
3. **Propagate the orbit in 30 s steps.** Classical fourth-order Runge–Kutta (RK4) advances the mean semimajor axis under applied thrust and drag. Each RK4 stage interpolates log drag in altitude using the current 300 s table slice. Propellant mass decreases in proportion to applied impulse through $I_{sp}g_0$, with $I_{sp}=550$ s.

Each case in a window uses the same atmosphere. The integrated state consists of mean semimajor axis and mass. The controllers receive the simulator's exact state. Exported nominal heights use $a-R_\mathrm{E}$, while the atmosphere model uses the geodetic altitude of each sample. The observed indices and centered flux mean make this a retrospective study. See [the model equations and assumptions](docs/theory.md).

### Main-mission policies

| Strategy | Thrust request |
| --- | --- |
| Periodic (`periodic`) | At startup and every 12 hours, add an impulse credit based on drag at the initial reference orbit and time. Request full thrust while the balance is positive and deduct each applied impulse. |
| Hysteresis (`hysteresis`) | Request full thrust below −500 m. Release the request above +300 m. Keep the previous request at or between the thresholds. |
| Predictive hysteresis (`predictiveHysteresis`) | Project the offset 15 minutes ahead under the current drag with zero thrust. Use that projected offset for the −500 m trigger and the current offset for the +300 m release. |

### Power, propulsion, and settlement

The 5,400 s power cycle provides 80 W during the configured open fraction and 0 W outside it. The thruster warms up for 600 s at 50 W, fires for at least 900 s, cools down for 1,200 s, and rests for at least 1,800 s. Startup requires enough time for warmup and the minimum burn in both the current power window and the remaining mission. The main phase requests the full 0.55 mN. During settlement, firing thrust ranges from 10% to 100% of full thrust, with power proportional to thrust. Energy totals include warmup and firing.

From day 30, the common settlement controller raises the target by the predicted decay during the closed part of the power cycle. It caps the adjusted target at the upper service limit. It requests thrust when the simulated orbit falls more than 1 m below that adjusted target and uses a 1,200 s response time to size the correction.

In the final power cycle, the controller previews three plans with the actuator constraints applied. They start the thrust request immediately, start it at the latest feasible warmup time, or issue no new request. It first prioritizes plans free of power faults and minimum-burn aborts, then compares the largest service-band violation and the absolute terminal error. A tie favors later firing. The request schedule stays fixed while the controller recalculates thrust at each step.

## Historical study and results

Each combination of window, initial mass (25, 35.6, or 50 kg), and power-open fraction (60%, 80%, or 100%) runs with two targets and three policies. That gives 270 runs and 45 directly comparable cases per target and policy.

| Window key | UTC start |
| --- | --- |
| `solarMinimum` | 2019-11-15 |
| `solarCycleRise` | 2022-02-01 |
| `may2024Storm` | 2024-05-01 |
| `oct2024Storm` | 2024-10-10 |
| `cycleDeclineSample` | 2025-09-01 |

| Strategy | Qualified in RQ1 | Qualified in RQ2 |
| --- | ---: | ---: |
| Periodic | 41 / 45 (91.1%) | 41 / 45 (91.1%) |
| Hysteresis | 45 / 45 (100%) | 45 / 45 (100%) |
| Predictive hysteresis | 45 / 45 (100%) | 45 / 45 (100%) |

All 270 runs met the terminal and resource criteria. Periodic control exceeded the service band in four 25 kg cases for each target across the May and October 2024 storm windows. The chart's propellant and energy averages use the 41 cases per target where all three strategies qualified. These rates describe the selected historical cases. See [the experimental design and results](docs/experiments.md).

![Mission success, mean propellant use, and mean energy use for both terminal targets and all three strategies](data/results/historicalStudy/performance.png)

### Study outputs

The archive includes the reference full-study results in [data/results/historicalStudy](data/results/historicalStudy/). A fresh study writes these files to its output directory.

| File | Contents |
| --- | --- |
| `runs.csv` | One row per case with pass flags, terminal error, service-band violations, propellant in grams, energy in Wh, and actuator counts. |
| `summary.csv` | Qualification rates by target and policy, plus mean propellant and energy across cases where every policy in the study qualified. |
| `paired.csv` | Head-to-head qualification counts for matched windows, masses, and power fractions. Written when the study compares multiple policies. |
| `atmosphere.csv` | Orbit-averaged density statistics, temperature range, and activity indices at the nominal reference orbit. |
| `metadata.json` | Configuration, dependency versions, weather CSV SHA-256, and case count. |
| `trace.csv` | Optional single-case time series for offset, mass, violations, and actuator state. Thrust, power, and drag describe the step ending at each row. |

### Browse or regenerate orbit tracks

Open [the archived HTML index](data/results/orbitTracks/index.html) in a local browser to filter the 270 runs and open their `track.svg` plots or `track.csv` time series. The archived tracks sample every 15 minutes and retain the offset extrema and maximum service-band violation across the 30 s integration nodes in each interval. The [CSV index](data/results/orbitTracks/index.csv) lists each run's paths and summary metrics.

```bash
python -m pip install -r docs/orbitTrackRequirements.txt
python -m scripts.exportTracks --jobs 5 --output data/results/orbitTracksNew
```

The exporter reruns cases with tracing enabled. Use `--window`, `--rq`, `--policy`, `--mass`, and `--power-fraction` to select cases. Add `--sample-seconds 30` to export all 106,561 integration nodes in a completed default run. See [the track file guide](docs/orbitTracks.md).

For a strict check, pass `--baseline data/results/reproduced/runs.csv` after running the full study in the same environment. The check is sensitive to small numerical differences. A Python 3.12 pilot run matched all six archived qualification outcomes with a maximum difference of about 1.5 µm in the final offset.

## Change the configuration or weather data

Copy [data/config.toml](data/config.toml) to change the reference orbit, atmosphere grid, propulsion, mission targets, controller settings, or study matrix. Timing settings must align with the integration step, and each power-open window must end on an integration node. The atmosphere cadence must divide three hours.

For new dates, update the windows in your TOML file and extract a subset from the GFZ text archive. The extraction includes the surrounding dates needed for the centered flux mean and geomagnetic history. The runner checks coverage before running the study. [GFZ ASCII archive](https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt)

```bash
python -m scripts.prepareWeather Kp_ap_Ap_SN_F107_since_1932.txt myWeather.csv --config myConfig.toml
python run.py full --config myConfig.toml --weather myWeather.csv
```

## Verify the model

```bash
python -m scripts.verify
python -m scripts.verify --refine data/results/stormCheck.csv
```

The first command checks analytical thrust and mass dynamics, Earth geometry, geomagnetic history, and actuator timing. The second also repeats a 48-hour May 2024 storm case at finer resolution. In the [archived comparison](data/results/stormDiscretization.csv), all six cases retained their qualification status and the largest terminal offset change was 0.400 m.

## Project map

| Path | Role |
| --- | --- |
| [run.py](run.py) | CLI, case selection, parallel execution across windows, and output paths. |
| [scripts/spaceWeather.py](scripts/spaceWeather.py) and [scripts/prepareWeather.py](scripts/prepareWeather.py) | Read the historical CSV and prepare new subsets of the GFZ archive. |
| [scripts/atmosphere.py](scripts/atmosphere.py) | Orbital sampling, geodetic conversion, NRLMSIS calls, and the drag table. |
| [scripts/control.py](scripts/control.py) and [scripts/propulsion.py](scripts/propulsion.py) | Main and settlement controllers, power availability, and actuator state transitions. |
| [scripts/simulation.py](scripts/simulation.py) and [scripts/study.py](scripts/study.py) | RK4, mass and energy accounting, qualification, configuration validation, and study reports. |
| [scripts/verify.py](scripts/verify.py) and [scripts/exportTracks.py](scripts/exportTracks.py) | Model checks and per-run CSV, SVG, and HTML exports. |
| [data/config.toml](data/config.toml) and [data/gfzHistorical.csv](data/gfzHistorical.csv) | Default study settings and bundled observed indices. |
| [docs/theory.md](docs/theory.md), [docs/experiments.md](docs/experiments.md), and [docs/orbitTracks.md](docs/orbitTracks.md) | Equations, study methodology, and the track format. |

## Data and model references

- GFZ Potsdam observed F10.7, Ap, and ap indices. [Data record](https://doi.org/10.5880/Kp.0001) · [Data provenance](docs/experiments.md#space-weather-data-provenance)
- Emmert et al., NRLMSIS 2.1 atmosphere model. [Model paper](https://doi.org/10.1029/2022JA030896) · [pymsis API](https://swxtrec.github.io/pymsis/reference/generated/pymsis.calculate.html)
