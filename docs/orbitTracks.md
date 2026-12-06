# VLEO-MSIS orbit tracks by run

The orbit track exporter uses the simulator's existing trace option. The 270 runs are checked against the summary metrics in the historical study archive.

## Open the archived results

After extracting the ZIP, open `data/results/orbitTracks/index.html` in your browser. Search by date, mission, strategy, mass, or power availability. For example, `RQ2 25 2024-05` shows the matching runs. Select **Plot** to open the SVG or **CSV** to open the time series for a run. The file `index.csv` lists run summaries, file paths, and offset extrema.

Each run links to its historical atmospheric window and shows its median density. The atmospheric table reports the density minimum, median, maximum, and 5th and 95th percentiles, plus the temperature range, mean observed previous-day F10.7, peak daily Ap, and peak three-hour ap. Density and temperature summarize the orbit-averaged NRLMSIS 2.1 output at the nominal reference orbit. Runs within a window share these conditions. The values describe the reference orbit over the full window.

| Item | Description |
|---|---|
| `track.svg` | Mean semimajor axis offset over 37 days, service limits, the day-30 phase transition, and the terminal target |
| `track.csv` | UTC and elapsed time, semimajor axis, nominal altitude, offset from the reference, and change since the previous row |
| Light blue ranges | Minimum and maximum offsets across the 30-second integration nodes in each output interval |
| Green shading | Seven-day settlement phase |
| Dashed red lines | Nominal ±1,000 m service band |
| Dotted green line | Terminal target of 0 m for RQ1 or +950 m for RQ2. The marker on the final day shows the ±10 m tolerance |

The location variable is the mean semimajor axis. The `referenceHeightM` column subtracts the reference Earth radius from the semimajor axis. The simulator omits the spacecraft's latitude, longitude, and instantaneous geodetic altitude.

The archived tables use **15-minute** intervals and include days 0, 30, and 37. The columns `intervalMinOffsetM`, `intervalMaxOffsetM`, and `intervalMaxViolationM` cover all integration nodes from the preceding row to the current row, including both endpoints. This retains violations between exported samples. The column `offsetChangeM` measures the change since the preceding table row. Thrust, power, and drag refer to the simulation step ending at that row. The first row records zero for those fields. Semimajor axis, offset, and violation values use meters to six decimal places.

## Regenerate the results

From the project root, use your project's Python environment. The installation command adds Matplotlib to the base dependencies.

```sh
python -m pip install -r docs/orbitTrackRequirements.txt
python -m scripts.exportTracks --jobs 5 --baseline data/results/historicalStudy/runs.csv --output data/results/orbitTracksNew
```

Use `--sample-seconds 30` to export each 30-second integration node. The example below selects one run.

```sh
python -m scripts.exportTracks --window may2024Storm --rq RQ2 --policy hysteresis --mass 35.6 --power-fraction 0.8 --sample-seconds 30 --output data/results/orbitTrackFullResolution
```

A 37-day table at 30-second resolution contains **106,561 nodes** including the starting state. The corresponding graph still displays extrema over roughly 15-minute intervals. Choose a new directory with `--output`. The `--baseline` argument checks run outcomes against an existing CSV and identifies any differing case and field.
