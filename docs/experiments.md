# Historical study design

## Study matrix

| Start (UTC) | Window | Conditions |
|---|---|---|
| 2019-11-15 | `solarMinimum` | Low solar flux |
| 2022-02-01 | `solarCycleRise` | Rising phase of the solar cycle |
| 2024-05-01 | `may2024Storm` | Includes the severe geomagnetic storm on 10 and 11 May |
| 2024-10-10 | `oct2024Storm` | Begins on the day of the severe geomagnetic storm |
| 2025-09-01 | `cycleDeclineSample` | Historical window from September 2025 |

The USGS documents both 2024 events. [10 May 2024](https://www.usgs.gov/programs/geomagnetism/science/may-10-2024-magnetic-disturbance) · [10 October 2024](https://www.usgs.gov/programs/geomagnetism/science/severe-magnetic-storm-ongoing)

Each window covers 30 days of the main mission and seven days of settlement. The design uses three initial masses (25, 35.6, and 50 kg) and three power availability fractions (60%, 80%, and 100%). Each window, mass, and power combination runs with two mission targets and three main-mission strategies. This gives **5 × 3 × 3 × 2 × 3 = 270 runs**, 135 per research question, and 45 paired blocks per research question and strategy.

The windows represent selected development cases. Runs within a window reuse the same atmosphere across masses and power availability fractions. The analysis reports descriptive outcomes for these cases. It makes no population inference about mission success and provides no confidence intervals based on treating the 270 rows as independent. Configuration and full study results are in `data/results/historicalStudy/`.

## Qualification and metrics

- **Service band.** Require $|a-a_0|\le 1000$ m at every integration node from the initial state through the end of day 37. The criterion covers sampled mean semimajor axis.
- **Terminal accuracy.** At the end of day 37, require absolute error of at most 10 m from the mission target, 0 m for RQ1 or +950 m for RQ2.
- **Resources.** Require a completed propagation, zero power faults or minimum-on aborts, and a propellant accounting discrepancy below $10^{-8}$ kg.
- **Qualification.** Require all three criteria. The denominator includes incomplete runs.
- **Paired comparison.** Compare success within each research question for the same window, mass, and power availability. Fuel and energy averages use blocks where all three strategies qualify. The averages are blank when no block qualifies across all strategies.

## Space weather data provenance

The file `data/gfzHistorical.csv` is a subset of the GFZ archive downloaded on 18 November 2026. It retains observed F10.7, Ap, eight three-hour ap values, and the finalization status. The original 1 October start required a centered mean that included 26 August 2024, a day without a flux record in the archive. The study moved the start to the storm date of 10 October and rechecked the required input values for every window. The default study uses observed data without filling missing values. The subset omits sunspot counts.

[GFZ data portal](https://kp.gfz.de/en/data) · [Source ASCII archive](https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt) · [Data record](https://doi.org/10.5880/Kp.0001) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

For a new date range, copy `data/config.toml`, change the dates, download the GFZ text file, and extract the observations and required surrounding dates.

```sh
python -m scripts.prepareWeather Kp_ap_Ap_SN_F107_since_1932.txt myWeather.csv --config myConfig.toml
python run.py full --config myConfig.toml --weather myWeather.csv
```

The source archive checksum changes when GFZ updates the archive. Use these SHA-256 values to verify the archived study inputs.

| File | SHA-256 |
|---|---|
| Downloaded GFZ text archive | `163ce23306109976f98ff7cfee512715a6b07cf3f47a0408c45c448c2a7e9f60` |
| Packaged GFZ subset | `c03b1237bc08ef4285b6a70c6a0796d90a737aa979af9d01c1426c9c43225221` |

## Numerical checks

Checks cover drag-free thrust, thrust that balances drag, equatorial geometry, the J2000 sidereal angle, the seven-element ap history on a storm day, and warmup and power transitions. A 48-hour study during the May 2024 storm compared the default settings with a 15 s integration step, a 150 s atmosphere interval, 48 orbital samples, and a 2.5 km altitude grid. All six mission and strategy cases retained their qualification status. The largest change in terminal offset was 0.400 m. The maximum relative density difference at the reference orbit and common time nodes was about 0.001%. See `data/results/stormDiscretization.csv`. The check applies to this 48-hour window.

## Results for the 37-day runs

| Strategy | Qualified in RQ1 | Qualified in RQ2 |
|---|---:|---:|
| Periodic | 41 / 45 | 41 / 45 |
| Hysteresis | 45 / 45 | 45 / 45 |
| Predictive hysteresis | 45 / 45 | 45 / 45 |

All 270 runs completed and met the terminal and resource criteria. The four unsuccessful periodic blocks used a mass of 25 kg. Three occurred in the May 2024 window and one in the October 2024 window. Maximum main-mission service band exceedances ranged from 3.47 to 11.67 m. The same blocks failed in both research questions. These small exceedances should be read in the context of the 30 s integration step, selected orbit, and periodic impulse budget. Predictive hysteresis produced zero additional successful blocks compared with hysteresis.

| Mission | Common successful blocks | Strategy | Mean propellant (g) | Mean energy (Wh) |
|---|---:|---|---:|---:|
| RQ1 | 41 | Periodic | 29.469 | 5,641.1 |
| RQ1 | 41 | Hysteresis | 29.590 | 5,634.6 |
| RQ1 | 41 | Predictive hysteresis | 29.590 | 5,634.1 |
| RQ2 | 41 | Periodic | 33.249 | 6,237.9 |
| RQ2 | 41 | Hysteresis | 33.376 | 6,162.8 |
| RQ2 | 41 | Predictive hysteresis | 33.375 | 6,162.9 |

At the reference semimajor axis, the lowest and highest orbit-averaged model densities were $5.71\times10^{-12}$ and $5.42\times10^{-11}$ kg/m³. These values apply to the modeled orbit at 51.6° inclination with fixed cross-sectional area and to the five historical windows.
