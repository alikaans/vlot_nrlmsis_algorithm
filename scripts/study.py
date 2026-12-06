"""Configure paired runs and write their auditable CSV results."""

import csv
import hashlib
import json
import tomllib
from datetime import date
from itertools import combinations, product
from pathlib import Path
from statistics import mean

import numpy as np
import pymsis

from scripts.atmosphere import buildAtmosphere
from scripts.control import policyNames
from scripts.simulation import simulate
from scripts.spaceWeather import SpaceWeather


traceColumns = (
    "elapsedS", "offsetM", "massKg", "previousStepThrustN", "previousStepPowerW",
    "previousStepInitialDragN", "violationM", "previousStepMode",
)


def loadConfig(configPath):
    with configPath.open("rb") as inputFile:
        config = tomllib.load(inputFile)
    mission = config["mission"]
    vehicle = config["vehicle"]
    orbit = config["orbit"]
    atmosphere = config["atmosphere"]
    control = config["control"]
    study = config["study"]
    stepS = mission["stepSeconds"]
    sampleSeconds = atmosphere["sampleSeconds"]
    cycleS = vehicle["powerCycleS"]
    timeSettings = (sampleSeconds, cycleS, vehicle["warmupS"], vehicle["minOnS"],
                    vehicle["cooldownS"], vehicle["minOffS"], control["periodicIntervalS"])
    if type(stepS) is not int or stepS <= 0:
        raise ValueError("stepSeconds must be a positive integer")
    if any(type(value) is not int or value <= 0 or value % stepS for value in timeSettings):
        raise ValueError("Timing parameters must be positive whole multiples of stepSeconds")
    if 10800 % sampleSeconds or 86400 % cycleS or 86400 % stepS:
        raise ValueError("Atmosphere cadence must divide 3 h. Power cycle and step must divide a day.")
    powerFractions = (*study["powerFractions"], study["pilotPowerFraction"])
    for fraction in powerFractions:
        openS = fraction * cycleS
        if not 0 < fraction <= 1 or abs(openS / stepS - round(openS / stepS)) > 1e-9:
            raise ValueError("Each power-open window must end on a simulation node")
    if control["periodicGain"] < 0 or control["lowerTriggerM"] >= control["upperTriggerM"]:
        raise ValueError("Check impulse gain and hysteresis thresholds")
    if (not 0 < vehicle["minimumThrottle"] <= 1
            or vehicle["availablePowerW"] < vehicle["nominalPowerW"]
            or min(vehicle["standardGravityMS2"], vehicle["specificImpulseS"],
                   vehicle["maxThrustN"], vehicle["nominalPowerW"]) <= 0):
        raise ValueError("Check propulsion and power parameters")
    if (not all(type(mission[key]) is int and mission[key] > 0 for key in ("mainDays", "settlementDays"))
            or mission["serviceHalfBandM"] <= 0 or mission["terminalToleranceM"] <= 0
            or control["settlementResponseS"] <= 0 or control["predictionS"] <= 0
            or not all(abs(mission[key]) <= mission["serviceHalfBandM"] for key in ("rq1TargetM", "rq2TargetM"))):
        raise ValueError("Check mission durations, response times and target bands")
    if (not 0 <= orbit["inclinationDeg"] <= 180 or not 0 <= orbit["earthFlattening"] < 1
            or min(orbit["earthRadiusM"], orbit["earthMu"], orbit["areaM2"],
                   orbit["dragCoefficient"], orbit["earthRotationRadS"]) <= 0):
        raise ValueError("Check orbital geometry and drag parameters")
    spacingM = atmosphere["heightStepM"]
    minimumM, maximumM = atmosphere["minHeightM"], atmosphere["maxHeightM"]
    referenceM = orbit["referenceHeightM"]
    if (type(spacingM) is not int or spacingM <= 0 or (maximumM - minimumM) % spacingM
            or minimumM < 0 or maximumM <= minimumM
            or type(atmosphere["orbitSamples"]) is not int or atmosphere["orbitSamples"] < 4
            or not minimumM < referenceM - mission["serviceHalfBandM"]
            or not maximumM > referenceM + mission["serviceHalfBandM"]):
        raise ValueError("Altitude grid must extend beyond the service band")
    if (not study["massesKg"] or not study["powerFractions"]
            or not all(np.isfinite(massKg) and massKg > 0
                       for massKg in (*study["massesKg"], study["pilotMassKg"]))
            or len(set(study["massesKg"])) != len(study["massesKg"])
            or len(set(study["powerFractions"])) != len(study["powerFractions"])
            or study["pilotWindow"] not in study["windows"]):
        raise ValueError("Check study masses, power fractions and pilot window")
    for windowDate in study["windows"].values():
        date.fromisoformat(windowDate)
    return config


def writeCsv(path, rows, columns=None):
    with path.open("w", encoding="utf-8", newline="") as output:
        if columns is not None:
            writer = csv.writer(output)
            writer.writerow(columns)
            writer.writerows(rows)
        else:
            writer = csv.DictWriter(output, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def runWindow(config, weatherPath, windowName, massesKg, powerFractions, missions, policies, tracePath):
    startDate = config["study"]["windows"][windowName]
    atmosphere = buildAtmosphere(config, SpaceWeather(weatherPath), date.fromisoformat(startDate))
    records = []
    windowColumns = ("window", "utcStart", "rq", "targetM", "massKg", "powerFraction", "policy")
    for (rq, targetM), massKg, powerFraction, policy in product(
        missions.items(), massesKg, powerFractions, policies
    ):
        metrics, trace = simulate(config, atmosphere, policy, massKg, powerFraction, targetM, tracePath is not None)
        caseValues = (windowName, startDate, rq, targetM, massKg, powerFraction, policy)
        records.append({**dict(zip(windowColumns, caseValues)), **metrics})
        if tracePath is not None:
            writeCsv(tracePath, trace, traceColumns)

    return records, summarizeAtmosphere(atmosphere, config["orbit"]["referenceHeightM"], windowName, startDate)


def summarizeAtmosphere(atmosphere, referenceM, windowName, startDate):
    """Summarize orbit-averaged atmospheric conditions at the reference orbit."""
    density = np.array([np.exp(np.interp(referenceM, atmosphere.heightsM, np.log(row)))
                        for row in atmosphere.meanDensityKgM3])
    temperature = np.array([np.interp(referenceM, atmosphere.heightsM, row)
                            for row in atmosphere.meanTemperatureK])
    densityP05, densityP50, densityP95 = np.percentile(density, [5, 50, 95])
    return {
        "window": windowName, "utcStart": startDate,
        "meanDensityMinKgM3": float(min(density)),
        "meanDensityP05KgM3": float(densityP05),
        "meanDensityMedianKgM3": float(densityP50),
        "meanDensityP95KgM3": float(densityP95),
        "meanDensityMaxKgM3": float(max(density)),
        "meanTemperatureMinK": float(min(temperature)),
        "meanTemperatureMaxK": float(max(temperature)),
        "maxDailyAp": float(max(atmosphere.apInputs[:, 0])),
        "maxThreeHourAp": float(max(atmosphere.apInputs[:, 1])),
        "meanF107ObservedSfu": float(np.mean(atmosphere.f107)),
    }


def summarize(records, policies):
    summary, paired = [], []
    for rq in dict.fromkeys(row["rq"] for row in records):
        rqRows = [row for row in records if row["rq"] == rq]
        blocks = {}
        for row in rqRows:
            blockKey = (row["window"], row["massKg"], row["powerFraction"])
            blocks.setdefault(blockKey, {})[row["policy"]] = row
        common = [block for block in blocks.values()
                  if all(block[policy]["qualified"] for policy in policies)]
        for policy in policies:
            outcomes = [block[policy] for block in blocks.values()]
            qualified = sum(row["qualified"] for row in outcomes)
            summary.append({
                "rq": rq, "policy": policy, "runs": len(outcomes),
                "complete": sum(row["completed"] for row in outcomes),
                "servicePassed": sum(row["servicePass"] for row in outcomes),
                "terminalPassed": sum(row["terminalPass"] for row in outcomes),
                "resourcePassed": sum(row["resourcePass"] for row in outcomes),
                "qualified": qualified, "qualifiedFraction": qualified / len(outcomes),
                "commonQualifiedBlocks": len(common),
                "meanFuelGOnCommonQualifiedBlocks": mean(block[policy]["fuelG"] for block in common) if common else None,
                "meanEnergyWhOnCommonQualifiedBlocks": mean(block[policy]["energyWh"] for block in common) if common else None,
            })
        for first, second in combinations(policies, 2):
            firstOnly = sum(block[first]["qualified"] and not block[second]["qualified"] for block in blocks.values())
            secondOnly = sum(block[second]["qualified"] and not block[first]["qualified"] for block in blocks.values())
            both = sum(block[first]["qualified"] and block[second]["qualified"] for block in blocks.values())
            paired.append({
                "rq": rq, "firstPolicy": first, "secondPolicy": second, "blocks": len(blocks),
                "firstOnlyQualified": firstOnly, "secondOnlyQualified": secondOnly,
                "bothQualified": both, "neitherQualified": len(blocks) - firstOnly - secondOnly - both,
                "secondMinusFirstQualificationFraction": (secondOnly - firstOnly) / len(blocks),
            })
    return summary, paired


def saveStudy(outputDir, records, atmosphereRows, config, weatherPath, policies):
    summary, paired = summarize(records, policies)
    writeCsv(outputDir / "runs.csv", records)
    writeCsv(outputDir / "summary.csv", summary)
    if paired:
        writeCsv(outputDir / "paired.csv", paired)
    writeCsv(outputDir / "atmosphere.csv", atmosphereRows)
    metadata = {
        "model": "NRLMSIS 2.1",
        "pymsisVersion": pymsis.__version__,
        "numpyVersion": np.__version__,
        "weatherFile": Path(weatherPath).name,
        "weatherSha256": hashlib.sha256(weatherPath.read_bytes()).hexdigest(),
        "config": config,
        "cases": len(records),
    }
    (outputDir / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
