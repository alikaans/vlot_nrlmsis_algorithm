"""Analytical checks and a real-data storm-window discretization comparison."""

import argparse
from copy import deepcopy
from datetime import date
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from scripts.atmosphere import buildAtmosphere, earthRotationAngle, sampleGeometry
from scripts.control import policyNames
from scripts.propulsion import Actuator
from scripts.simulation import integrateStep, simulate
from scripts.spaceWeather import SpaceWeather
from scripts.study import loadConfig, writeCsv


def checkTheory(config, weather):
    orbit = config["orbit"]
    vehicle = config["vehicle"]
    a0M = orbit["earthRadiusM"] + orbit["referenceHeightM"]
    earthMu = orbit["earthMu"]
    exhaustSpeedMS = vehicle["standardGravityMS2"] * vehicle["specificImpulseS"]

    def zeroDrag(_):
        return 0.0

    def constantDrag(_):
        return vehicle["maxThrustN"]

    durationS, massKg = 2700, 35.6
    thrustN = vehicle["maxThrustN"]
    deltaM, finalMassKg, fuelKg = integrateStep(
        0, massKg, thrustN, durationS, zeroDrag, a0M, earthMu, exhaustSpeedMS
    )
    exactFuelKg = thrustN * durationS / exhaustSpeedMS
    exactDeltaVMS = exhaustSpeedMS * log(massKg / (massKg - exactFuelKg))
    exactAxisM = (1 / sqrt(a0M) - exactDeltaVMS / sqrt(earthMu)) ** -2
    np.testing.assert_allclose(finalMassKg, massKg - exactFuelKg, rtol=0, atol=1e-12)
    np.testing.assert_allclose(fuelKg, exactFuelKg, rtol=0, atol=1e-12)
    np.testing.assert_allclose(a0M + deltaM, exactAxisM, rtol=0, atol=2e-7)
    balancedOffsetM, *_ = integrateStep(
        0, massKg, thrustN, durationS, constantDrag, a0M, earthMu, exhaustSpeedMS
    )
    assert balancedOffsetM == 0.0

    equatorial = dict(orbit, inclinationDeg=0.0, raanDeg=0.0)
    _, latitude, altitudeKm, factor = sampleGeometry(np.array([300000.0]), equatorial, 24)
    speedMS = sqrt(earthMu / (orbit["earthRadiusM"] + 300000))
    relativeSpeedMS = speedMS - orbit["earthRotationRadS"] * (orbit["earthRadiusM"] + 300000)
    np.testing.assert_allclose(latitude, 0.0, atol=1e-12)
    np.testing.assert_allclose(altitudeKm, 300.0, atol=1e-9)
    np.testing.assert_allclose(factor, 0.5 * orbit["dragCoefficient"] * orbit["areaM2"] * relativeSpeedMS**2)
    angle = earthRotationAngle(np.array(["2000-01-01T12:00:00"], dtype="datetime64[s]"))
    np.testing.assert_allclose(angle, 280.46061837 * pi / 180, rtol=0, atol=1e-12)

    day = date(2024, 5, 11)
    times, dailyFlux, averageFlux, ap = weather.modelInputs(day, 10800, 8)
    assert str(times[1]) == "2024-05-11T03:00:00"
    expected = np.array([271, 236, 400, 300, 300, 32.125, 3.875])
    np.testing.assert_allclose(ap[1], expected)
    assert np.all(dailyFlux == weather.observedFlux(date(2024, 5, 10)))
    assert np.all(np.isfinite(averageFlux) & (averageFlux > 0))

    stepS = config["mission"]["stepSeconds"]
    openSeconds = 3240
    cycleS = vehicle["powerCycleS"]
    actuator = Actuator(elapsedS=vehicle["minOffS"])
    burnS, heatS = 0, 0
    for timeS in range(0, cycleS, stepS):
        actualN, powerW, aborted, faulted, _ = actuator.step(
            timeS, stepS, cycleS, True, thrustN, vehicle, openSeconds
        )
        assert not aborted and not faulted
        if timeS >= openSeconds:
            assert actualN == powerW == 0
        burnS += stepS * (actualN > 0)
        heatS += stepS * (powerW > 0 and actualN == 0)
    assert heatS == vehicle["warmupS"]
    assert burnS == openSeconds - heatS
    print("Analytical dynamics, geometry, space-weather history and actuator checks passed.")


def compareDiscretizations(config, weather, output):
    base = deepcopy(config)
    base["mission"].update(mainDays=1, settlementDays=1)
    fine = deepcopy(base)
    fine["atmosphere"].update(sampleSeconds=150, orbitSamples=48, heightStepM=2500)
    fine["mission"]["stepSeconds"] = 15
    startDay = date(2024, 5, 10)
    baseAtmosphere = buildAtmosphere(base, weather, startDay)
    fineAtmosphere = buildAtmosphere(fine, weather, startDay)
    baseIdx = np.searchsorted(baseAtmosphere.heightsM, config["orbit"]["referenceHeightM"])
    fineIdx = np.searchsorted(fineAtmosphere.heightsM, config["orbit"]["referenceHeightM"])
    densityBase = baseAtmosphere.meanDensityKgM3[:, baseIdx]
    densityFine = fineAtmosphere.meanDensityKgM3[::2, fineIdx]
    maxRelativeDensityDifference = float(np.max(np.abs(densityBase / densityFine - 1)))
    assert maxRelativeDensityDifference < 0.01
    rows = []
    for rq, targetKey in (("RQ1", "rq1TargetM"), ("RQ2", "rq2TargetM")):
        for policy in policyNames:
            targetM = config["mission"][targetKey]
            baseRun, _ = simulate(base, baseAtmosphere, policy, 35.6, 0.8, targetM, False)
            fineRun, _ = simulate(fine, fineAtmosphere, policy, 35.6, 0.8, targetM, False)
            assert baseRun["resourcePass"] and fineRun["resourcePass"]
            rows.append({
                "utcStart": startDay.isoformat(),
                "rq": rq, "policy": policy, "baseQualified": baseRun["qualified"],
                "fineQualified": fineRun["qualified"],
                "baseTerminalErrorM": baseRun["terminalErrorM"],
                "fineTerminalErrorM": fineRun["terminalErrorM"],
                "fineMinusBaseTerminalM": fineRun["terminalErrorM"] - baseRun["terminalErrorM"],
                "fineMinusBaseMaxViolationM": fineRun["maxViolationM"] - baseRun["maxViolationM"],
                "fineMinusBaseFuelG": fineRun["fuelG"] - baseRun["fuelG"],
                "maxRelativeDensityDifferenceAtCommonNodes": maxRelativeDensityDifference,
            })
    output.parent.mkdir(exist_ok=True, parents=True)
    writeCsv(output, rows)
    print(f"Saved 6 base/refined comparisons to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", type=Path, help="Write a real-world storm-window comparison CSV")
    args = parser.parse_args()
    dataDir = Path(__file__).resolve().parents[1] / "data"
    config = loadConfig(dataDir / "config.toml")
    weather = SpaceWeather(dataDir / "gfzHistorical.csv")
    checkTheory(config, weather)
    if args.refine:
        compareDiscretizations(config, weather, args.refine)


if __name__ == "__main__":
    main()
