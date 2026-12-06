"""Run the VLEO NRLMSIS study from a terminal."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import date
from pathlib import Path
from tempfile import mkdtemp

from scripts.control import policyNames
from scripts.spaceWeather import SpaceWeather
from scripts.study import loadConfig, runWindow, saveStudy


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pilot", "full", "single"), nargs="?", default="pilot")
    parser.add_argument("--config", type=Path, default=root / "data/config.toml")
    parser.add_argument("--weather", type=Path, default=root / "data/gfzHistorical.csv")
    parser.add_argument("--output", type=Path, help="New output directory")
    parser.add_argument("--window", help="Choose one configured historical window")
    parser.add_argument("--jobs", type=int, default=1, help="Maximum parallel historical windows")
    parser.add_argument("--rq", choices=("RQ1", "RQ2"), default="RQ1")
    parser.add_argument("--policy", choices=policyNames, default="hysteresis")
    parser.add_argument("--mass", type=float, help="Initial mass in kg for a single run")
    parser.add_argument("--power-fraction", type=float, help="Power-open fraction for a single run")
    parser.add_argument("--trace", action="store_true", help="Save every node for a single run")
    args = parser.parse_args()

    try:
        config = loadConfig(args.config)
        study = config["study"]
        missions = {rq: config["mission"][f"{rq.lower()}TargetM"] for rq in ("RQ1", "RQ2")}
        policies = policyNames
        windows = list(study["windows"]) if args.mode == "full" else [study["pilotWindow"]]
        if args.window:
            if args.window not in study["windows"]:
                raise ValueError(f"Unknown window {args.window}. Choose from {', '.join(study['windows'])}.")
            windows = [args.window]
        massesKg = study["massesKg"] if args.mode == "full" else [study["pilotMassKg"]]
        powerFractions = study["powerFractions"] if args.mode == "full" else [study["pilotPowerFraction"]]
        if args.mode == "single":
            missions = {args.rq: missions[args.rq]}
            policies = (args.policy,)
            if args.mass is not None:
                if not 0 < args.mass < float("inf"):
                    raise ValueError("Single-run mass must be finite and positive")
                massesKg = [args.mass]
            if args.power_fraction is not None:
                fraction = args.power_fraction
                nodes = fraction * config["vehicle"]["powerCycleS"] / config["mission"]["stepSeconds"]
                if not 0 < fraction <= 1 or abs(nodes - round(nodes)) > 1e-9:
                    raise ValueError("Power-open window must end on a simulation node")
                powerFractions = [fraction]
        elif args.trace or args.mass is not None or args.power_fraction is not None:
            raise ValueError("Use single mode with --trace, --mass or --power-fraction")
        if args.jobs < 1:
            raise ValueError("--jobs must be positive")
        weather = SpaceWeather(args.weather)
        mission = config["mission"]
        binCount = 8 * (mission["mainDays"] + mission["settlementDays"])
        for windowName in windows:
            startDay = date.fromisoformat(study["windows"][windowName])
            weather.modelInputs(startDay, 10800, binCount)
        if args.output is None:
            parent = root / "data/results"
            parent.mkdir(parents=True, exist_ok=True)
            outputDir = Path(mkdtemp(prefix=f"{args.mode}-", dir=parent))
        else:
            outputDir = args.output.resolve()
            outputDir.mkdir(parents=True, exist_ok=False)
        tracePath = outputDir / "trace.csv" if args.trace else None
        runs, atmosphereRows = [], []
        workers = min(args.jobs, len(windows))
        if workers == 1:
            for windowName in windows:
                records, diagnostics = runWindow(
                    config, args.weather, windowName, massesKg, powerFractions, missions, policies, tracePath
                )
                runs.extend(records)
                atmosphereRows.append(diagnostics)
                print(f"{windowName}: {len(records)} runs", flush=True)
        else:
            with ProcessPoolExecutor(max_workers=workers) as executor:
                futures = {
                    windowName: executor.submit(
                        runWindow, config, args.weather, windowName, massesKg, powerFractions,
                        missions, policies, tracePath
                    )
                    for windowName in windows
                }
                for windowName, future in futures.items():
                    records, diagnostics = future.result()
                    runs.extend(records)
                    atmosphereRows.append(diagnostics)
                    print(f"{windowName}: {len(records)} runs", flush=True)
        saveStudy(outputDir, runs, atmosphereRows, config, args.weather, policies)
    except (OSError, ValueError) as error:
        parser.exit(2, f"Error: {error}\n")
    print(f"Saved {len(runs)} runs to {outputDir}")


if __name__ == "__main__":
    main()
