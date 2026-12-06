"""Export per-run orbit traces using the existing simulator's keepTrace option."""

import argparse
import csv
import math
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import date, timedelta
from html import escape
from itertools import product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scripts.atmosphere import buildAtmosphere
from scripts.control import policyNames
from scripts.simulation import simulate
from scripts.spaceWeather import SpaceWeather
from scripts.study import loadConfig, summarizeAtmosphere, writeCsv


policyLabels = {
    "periodic": "Periodic",
    "hysteresis": "Hysteresis",
    "predictiveHysteresis": "Predictive hysteresis",
}
traceColumns = (
    "timeUtc", "elapsedS", "elapsedDay", "phase", "semiMajorAxisM", "referenceHeightM",
    "offsetM", "offsetChangeM", "intervalMinOffsetM", "intervalMaxOffsetM",
    "intervalMaxViolationM", "massKg", "previousStepThrustN", "previousStepPowerW",
    "previousStepInitialDragN",
)


def sampledIntervals(trace, intervalS, mainS):
    """Keep start, phase boundary and final node, and return each interval's slice."""
    endIndex = len(trace) - 1
    indices = [0]
    if endIndex:
        stepS = trace[1][0] - trace[0][0]
        stride = intervalS // stepS
        indices = sorted({*range(0, endIndex, stride), min(mainS // stepS, endIndex), endIndex})
    return zip([0, *indices[:-1]], indices)


def saveTrace(path, trace, intervalS, a0M, height0M, mainS, startDay):
    offsets = np.fromiter((row[1] for row in trace), dtype=float, count=len(trace))
    violations = np.fromiter((row[6] for row in trace), dtype=float, count=len(trace))
    startTime = np.datetime64(startDay, "s")
    offsetsByInterval = []
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(traceColumns)
        for left, right in sampledIntervals(trace, intervalS, mainS):
            elapsedS, offsetM, massKg, thrustN, powerW, dragN, _, _ = trace[right]
            interval = slice(left, right + 1)
            lowM = float(offsets[interval].min())
            highM = float(offsets[interval].max())
            exceedM = float(violations[interval].max())
            timeUtc = str(startTime + np.timedelta64(elapsedS, "s")) + "Z"
            phase = "main" if elapsedS < mainS else "settlement"
            writer.writerow((
                timeUtc, elapsedS, f"{elapsedS / 86400:.8f}", phase,
                f"{a0M + offsetM:.6f}", f"{height0M + offsetM:.6f}", f"{offsetM:.6f}",
                f"{offsetM - offsets[left]:.6f}", f"{lowM:.6f}", f"{highM:.6f}",
                f"{exceedM:.6f}", f"{massKg:.9f}", f"{thrustN:.10g}", f"{powerW:.8g}",
                f"{dragN:.10g}",
            ))
            offsetsByInterval.append((elapsedS, offsetM, lowM, highM))
    return offsetsByInterval, float(offsets.min()), float(offsets.max())


def drawTrack(path, points, metrics, mission, startDay, caseLabel, targetM, referenceKm):
    seconds, offsets, low, high = np.asarray(points).T
    days = seconds / 86400
    mainDays = mission["mainDays"]
    finishDays = mainDays + mission["settlementDays"]
    band = mission["serviceHalfBandM"]
    tolerance = mission["terminalToleranceM"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(9.6, 4.6), layout="constrained")
    fig.set_facecolor("#F7F9FB")
    ax.set_facecolor("#FFFFFF")
    fig.suptitle("Semimajor axis over time", x=.06, ha="left", fontsize=17, weight="bold", color="#18344D")
    ax.set_title(caseLabel, loc="left", fontsize=10, pad=10, color="#415C70")
    ax.axvspan(mainDays, finishDays, color="#DCEFED", alpha=.55, linewidth=0)
    ax.axvline(mainDays, color="#2B706D", linewidth=.9)
    ax.axhline(band, color="#A74432", ls="--", lw=1, label="Service band")
    ax.axhline(-band, color="#A74432", ls="--", lw=1)
    ax.vlines(days, low, high, color="#82B5CE", lw=.7, alpha=.6, label="Interval min/max")
    ax.plot(days, offsets, color="#235179", linewidth=1.05, label="Semimajor axis offset")
    ax.hlines(targetM, mainDays, finishDays, color="#15756F", lw=1.15, ls=":", label="Terminal target")
    ax.errorbar([finishDays], [targetM], yerr=tolerance, fmt="none", ecolor="#15756F", capsize=4)
    ax.scatter([days[-1]], [offsets[-1]], color="#235179", s=22, zorder=5)
    ax.set_xlim(0, finishDays + .25)
    ax.set_xticks(sorted({0, *range(5, finishDays, 5), mainDays, finishDays}))
    ax.set_xlabel(f"Mission day · UTC start {startDay} · nominal reference {referenceKm:g} km")
    ax.set_ylabel("Offset from reference (m)")
    ax.grid(color="#E3EAF0", linewidth=.7, zorder=0)
    for spine in ax.spines.values():
        spine.set_color("#CEDCE6")
    bottom, top = min(-band, float(low.min())), max(band, float(high.max()))
    padM = .085 * (top - bottom)
    ax.set_ylim(bottom - padM, top + padM)
    ax.legend(loc="lower left", bbox_to_anchor=(0, -.29), ncol=4, frameon=False, fontsize=8)
    label = "Qualified" if metrics["qualified"] else "Failed"
    maxViolationM = metrics["maxViolationM"]
    ax.text(.99, .02, f"{label} · max service violation {maxViolationM:.2f} m",
            transform=ax.transAxes, fontsize=8, ha="right", color="#415C70",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": .85, "pad": 2})
    fig.savefig(path, format="svg", metadata={"Date": None})
    plt.close(fig)


def exportWindow(config, window, weatherPath, output, sampleSeconds, caseFilters):
    study, mission, orbit = config["study"], config["mission"], config["orbit"]
    startDay = date.fromisoformat(study["windows"][window])
    atmosphere = buildAtmosphere(config, SpaceWeather(weatherPath), startDay)
    a0M = orbit["earthRadiusM"] + orbit["referenceHeightM"]
    mainS = mission["mainDays"] * 86400
    referenceKm = orbit["referenceHeightM"] / 1000
    missionKeys, policies, massesKg, powerFractions = caseFilters
    exported = []
    for rq, policy, massKg, powerFraction in product(missionKeys, policies, massesKg, powerFractions):
        targetM = mission[f"{rq.lower()}TargetM"]
        key = f"{rq}_{massKg:g}kg_{powerFraction * 100:g}pct_{policy}"
        relativeFolder = Path(window) / key
        folder = output / relativeFolder
        folder.mkdir(parents=True, exist_ok=False)
        metrics, trace = simulate(config, atmosphere, policy, massKg, powerFraction, targetM, True)
        graphIntervals = max(sampleSeconds, 900 // mission["stepSeconds"] * mission["stepSeconds"])
        points, minM, maxM = saveTrace(
            folder / "track.csv", trace, sampleSeconds, a0M, orbit["referenceHeightM"], mainS, startDay
        )
        if graphIntervals != sampleSeconds:
            offsets = np.fromiter((item[1] for item in trace), dtype=float, count=len(trace))
            points = [(trace[right][0], trace[right][1], offsets[left:right + 1].min(),
                       offsets[left:right + 1].max())
                      for left, right in sampledIntervals(trace, graphIntervals, mainS)]
        title = f"{rq} · {policyLabels[policy]} · {massKg:g} kg · {powerFraction * 100:g}% power availability"
        drawTrack(folder / "track.svg", points, metrics, mission, startDay, title, targetM, referenceKm)
        exported.append({
            "window": window, "utcStart": startDay.isoformat(), "rq": rq, "policy": policy,
            "massKg": massKg, "powerFraction": powerFraction, "targetM": targetM,
            **metrics, "trackMinOffsetM": minM, "trackMaxOffsetM": maxM,
            "rawNodes": len(trace), "exportIntervalS": sampleSeconds,
            "trackCsv": (relativeFolder / "track.csv").as_posix(),
            "trackSvg": (relativeFolder / "track.svg").as_posix(),
        })
    return exported, summarizeAtmosphere(atmosphere, orbit["referenceHeightM"], window, startDay.isoformat())


def validateBaseline(path, records):
    """Compare every science/result field against the existing study."""
    fields = ("window", "rq", "policy", "massKg", "powerFraction")
    with path.open(encoding="utf-8-sig", newline="") as source:
        oldRows = {}
        for row in csv.DictReader(source):
            key = tuple(row[field] for field in fields)
            if key in oldRows:
                raise ValueError(f"Duplicate baseline case {key}")
            oldRows[key] = row
    for row in records:
        key = tuple(str(row[field]) for field in fields)
        if key not in oldRows:
            raise ValueError(f"Baseline case not found for {key}")
        previous = oldRows[key]
        for field, value in previous.items():
            current = row[field]
            if isinstance(current, float):
                equal = math.isclose(current, float(value), rel_tol=1e-10, abs_tol=1e-8)
            else:
                equal = ("" if current is None else str(current)) == value
            if not equal:
                raise ValueError(f"Baseline mismatch for {key}, {field}: {current} != {value}")


windowLabels = {
    "solarMinimum": "Solar minimum",
    "solarCycleRise": "Rising solar cycle",
    "may2024Storm": "May 2024 geomagnetic storm",
    "oct2024Storm": "October 2024 geomagnetic storm",
    "cycleDeclineSample": "September 2025 historical window",
}


def writeIndex(path, records, atmosphereRows, config):
    """Build a browser-openable local index. Each link is relative to this file."""
    atmosphereByWindow = {item["window"]: item for item in atmosphereRows}
    mission = config["mission"]
    missionDays = mission["mainDays"] + mission["settlementDays"]
    referenceKm = config["orbit"]["referenceHeightM"] / 1000
    atmosphereTable = []
    for number, (window, item) in enumerate(atmosphereByWindow.items(), start=1):
        start = date.fromisoformat(item["utcStart"])
        end = start + timedelta(days=missionDays - 1)
        label = escape(windowLabels.get(window, window))
        medianDensity = float(item["meanDensityMedianKgM3"])
        densityMin, densityMax = (float(item[key]) for key in ("meanDensityMinKgM3", "meanDensityMaxKgM3"))
        densityP05, densityP95 = (float(item[key]) for key in ("meanDensityP05KgM3", "meanDensityP95KgM3"))
        temperatureMin, temperatureMax = (float(item[key]) for key in ("meanTemperatureMinK", "meanTemperatureMaxK"))
        meanFlux = float(item["meanF107ObservedSfu"])
        dailyAp, threeHourAp = (float(item[key]) for key in ("maxDailyAp", "maxThreeHourAp"))
        atmosphereTable.append(
            f'<tr id="atmosphere-{number}"><th scope="row">{label}</th><td>{start} to {end}</td>'
            f'<td>{medianDensity:.3e}</td><td>{densityMin:.3e} to {densityMax:.3e}</td>'
            f'<td>{densityP05:.3e} to {densityP95:.3e}</td>'
            f'<td>{temperatureMin:.1f} to {temperatureMax:.1f}</td>'
            f'<td>{meanFlux:.1f}</td><td>{dailyAp:g}</td><td>{threeHourAp:g}</td></tr>'
        )


    anchors = {window: f"atmosphere-{number}" for number, window in enumerate(atmosphereByWindow, start=1)}
    rows = []
    for item in records:
        label = "Qualified" if item["qualified"] else "Failed"
        final = item["finalOffsetM"]
        values = (
            item["utcStart"], item["rq"], policyLabels[item["policy"]], f"{item['massKg']:g}",
            f"{100 * item['powerFraction']:g}%", f"{final:.6f}" if final is not None else "Unavailable",
            f"{item['maxViolationM']:.3f}", label,
        )
        window = item["window"]
        label = escape(windowLabels.get(window, window))
        density = float(atmosphereByWindow[window]["meanDensityMedianKgM3"])
        cells = f'<td><a href="#{anchors[window]}">{label}</a></td><td>{density:.3e}</td>'
        cells += "".join(f"<td>{escape(value)}</td>" for value in values)
        csvLink, svgLink = escape(item["trackCsv"], quote=True), escape(item["trackSvg"], quote=True)
        rows.append(f'<tr>{cells}<td><a href="{svgLink}">Plot</a> · <a href="{csvLink}">CSV</a></td></tr>')
    content = """<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>VLEO-MSIS · Orbit tracks</title>
<style>
body{font:16px system-ui,sans-serif;color:#20354b;background:#f5f8fb;margin:2rem}
h1{margin-bottom:.5rem} table{border-collapse:collapse;width:100%;background:white;margin-top:1rem}
th,td{text-align:left;padding:.55rem .65rem;border-bottom:1px solid #dce6ed;white-space:nowrap}
thead th{background:#223d56;color:white} tbody th{font-weight:600} :target{outline:2px solid #087F77} tr:hover{background:#edf7f7} a{color:#0b625e}
input{padding:.45rem .55rem;border:1px solid #8da8bb;border-radius:.25rem} .scroll{overflow:auto}
</style>
<h1>VLEO-MSIS · Orbit tracks</h1>
<h2>Atmospheric conditions</h2>
<p>NRLMSIS 2.1 density and temperature are orbit-averaged at the nominal """ + f"{referenceKm:g} km" + """ reference.
Each value summarizes a full historical window shared by its runs. F10.7 is the mean of the observed previous-day flux
values supplied to the model. Daily Ap and three-hour ap are peak geomagnetic inputs.</p>
<div class="scroll"><table>
<thead><tr><th>Atmospheric window</th><th>Dates (UTC, inclusive)</th><th>Median density (kg/m³)</th>
<th>Density min to max (kg/m³)</th><th>Density P05 to P95 (kg/m³)</th><th>Temperature min to max (K)</th>
<th>Mean F10.7 (sfu)</th><th>Peak daily Ap</th><th>Peak three-hour ap</th></tr></thead>
<tbody>""" + "\n".join(atmosphereTable) + """</tbody></table></div>
<h2>Run results</h2>
<p>Open any run to view its semimajor axis plot or download its CSV.</p>
<label>Search runs <input id="filter" type="search" placeholder="e.g. RQ2 25 2024-05"></label>
<div class="scroll"><table>
<thead><tr><th>Atmospheric window</th><th>Median density (kg/m³)</th><th>Start (UTC)</th><th>Mission</th><th>Strategy</th><th>Mass (kg)</th>
<th>Power availability</th><th>Final offset (m)</th><th>Max violation (m)</th><th>Outcome</th><th>Files</th></tr></thead>
<tbody id="runResults">""" + "\n".join(rows) + """</tbody></table></div>
<script>
const filter=document.querySelector('#filter');
const rows=[...document.querySelectorAll('#runResults tr')];
filter.addEventListener('input',()=>{
  const words=filter.value.toLowerCase().trim().split(/\\s+/);
  for(const row of rows){
    const value=[...row.cells].map(cell=>cell.textContent.trim()).join(' ').toLowerCase();
    row.hidden=!words.every(word=>value.includes(word));
  }
});
</script></html>
"""
    path.write_text(content, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parents[1]
    parser.add_argument("--config", type=Path, default=root / "data/config.toml")
    parser.add_argument("--weather", type=Path, default=root / "data/gfzHistorical.csv")
    parser.add_argument("--output", type=Path, default=root / "data/results/orbitTracks")
    parser.add_argument("--baseline", type=Path, help="Verify all results against a prior runs.csv")
    parser.add_argument("--sample-seconds", type=int, default=900, help="CSV interval in seconds")
    parser.add_argument("--jobs", type=int, default=1, help="Parallel historical windows")
    parser.add_argument("--window", action="append", help="Select one or more configured windows")
    parser.add_argument("--rq", choices=("RQ1", "RQ2"))
    parser.add_argument("--policy", choices=policyNames)
    parser.add_argument("--mass", type=float)
    parser.add_argument("--power-fraction", type=float)
    args = parser.parse_args()
    try:
        config = loadConfig(args.config)
        study, stepS = config["study"], config["mission"]["stepSeconds"]
        if args.sample_seconds <= 0 or args.sample_seconds % stepS:
            raise ValueError("CSV interval must be a positive multiple of the simulator step")
        if args.jobs < 1:
            raise ValueError("--jobs must be positive")
        windows = args.window or list(study["windows"])
        unknown = set(windows).difference(study["windows"])
        if unknown or len(set(windows)) != len(windows):
            raise ValueError("Use unique configured windows")
        if any(Path(window).name != window or window in {".", ".."} for window in windows):
            raise ValueError("Window names must be plain directory names")
        if args.mass is not None and args.mass not in study["massesKg"]:
            raise ValueError("Select a configured mass")
        if args.power_fraction is not None and args.power_fraction not in study["powerFractions"]:
            raise ValueError("Select a configured power fraction")
        filters = (
            [args.rq] if args.rq else ["RQ1", "RQ2"],
            [args.policy] if args.policy else policyNames,
            [args.mass] if args.mass is not None else study["massesKg"],
            [args.power_fraction] if args.power_fraction is not None else study["powerFractions"],
        )
        output = args.output.resolve()
        output.mkdir(parents=True, exist_ok=False)
        byWindow, diagnosticsByWindow = {}, {}
        workers = min(args.jobs, len(windows))
        if workers == 1:
            for window in windows:
                byWindow[window], diagnosticsByWindow[window] = exportWindow(config, window, args.weather, output,
                                                args.sample_seconds, filters)
                print(f"{window}: {len(byWindow[window])} tracks", flush=True)
        else:
            with ProcessPoolExecutor(max_workers=workers) as executor:
                jobs = {executor.submit(exportWindow, config, window, args.weather, output,
                                        args.sample_seconds, filters): window for window in windows}
                for future in as_completed(jobs):
                    window = jobs[future]
                    byWindow[window], diagnosticsByWindow[window] = future.result()
                    print(f"{window}: {len(byWindow[window])} tracks", flush=True)
        records = [record for window in windows for record in byWindow[window]]
        if args.baseline:
            validateBaseline(args.baseline, records)
            print(f"Baseline matched: {len(records)} runs", flush=True)
        writeCsv(output / "index.csv", records)
        writeIndex(output / "index.html", records, [diagnosticsByWindow[window] for window in windows], config)
    except (OSError, ValueError) as error:
        parser.exit(2, f"Error: {error}\n")
    print(f"Saved {len(records)} CSV/SVG pairs to {output}")


if __name__ == "__main__":
    main()
