"""Integrate the circular mean-orbit model and apply the mission contract."""

from math import isfinite

from scripts.control import MainControl, orbitGain, settlementRequest
from scripts.propulsion import Actuator


def integrateStep(offsetM, massKg, thrustN, stepS, dragAtOffset, a0M, earthMu, exhaustSpeedMS):
    fuelKg = thrustN * stepS / exhaustSpeedMS
    halfMassKg = massKg - 0.5 * fuelKg
    finalMassKg = massKg - fuelKg
    if finalMassKg <= 0:
        raise ValueError("Integrated mass became nonpositive")

    def offsetRate(stageOffsetM, stageMassKg):
        gain = orbitGain(a0M + stageOffsetM, earthMu)
        return gain * (thrustN - dragAtOffset(stageOffsetM)) / stageMassKg

    k1 = offsetRate(offsetM, massKg)
    k2 = offsetRate(offsetM + 0.5 * stepS * k1, halfMassKg)
    k3 = offsetRate(offsetM + 0.5 * stepS * k2, halfMassKg)
    k4 = offsetRate(offsetM + stepS * k3, finalMassKg)
    return offsetM + stepS * (k1 + 2 * k2 + 2 * k3 + k4) / 6, finalMassKg, fuelKg


def simulate(config, atmosphere, policy, initialMassKg, powerFraction, targetM, keepTrace):
    orbit = config["orbit"]
    vehicle = config["vehicle"]
    mission = config["mission"]
    control = config["control"]
    stepS = mission["stepSeconds"]
    mainS = mission["mainDays"] * 86400
    finishS = mainS + mission["settlementDays"] * 86400
    openSeconds = round(powerFraction * vehicle["powerCycleS"])
    referenceHeightM = orbit["referenceHeightM"]
    a0M = orbit["earthRadiusM"] + referenceHeightM
    earthMu = orbit["earthMu"]
    exhaustSpeedMS = vehicle["standardGravityMS2"] * vehicle["specificImpulseS"]
    offsetM, massKg = 0.0, initialMassKg
    mainControl = MainControl(policy, atmosphere.dragForce(referenceHeightM, 0))
    actuator = Actuator(elapsedS=vehicle["minOffS"])
    plan = None
    powerFaults, minOnAborts, ignitions = 0, 0, 0
    energyJ, fuelAccountKg, maxViolationM, mainMaxViolationM = 0.0, 0.0, 0.0, 0.0
    elapsedS, onS, warmupS, violationS = 0, 0, 0, 0
    trace = []
    if keepTrace:
        trace.append((0, offsetM, massKg, 0.0, 0.0, 0.0, 0.0, "off"))
    status = "completed"
    for timeS in range(0, finishS, stepS):
        sampleIndex = timeS // atmosphere.sampleSeconds

        def dragAtOffset(queryOffsetM):
            return atmosphere.dragAtSample(referenceHeightM + queryOffsetM, sampleIndex)

        try:
            dragN = dragAtOffset(offsetM)
            if timeS < mainS:
                ratePerForce = orbitGain(a0M + offsetM, earthMu) / massKg
                requested = mainControl.request(timeS, offsetM, ratePerForce, dragN, control)
                thrustRequestN = vehicle["maxThrustN"]
            else:
                ratePerForce = orbitGain(a0M + offsetM, earthMu) / massKg
                requested, thrustRequestN, plan = settlementRequest(
                    timeS, finishS, stepS, openSeconds, actuator, vehicle, mission,
                    control, offsetM, targetM, ratePerForce, dragN, plan
                )
            thrustN, powerW, abort, fault, ignition = actuator.step(
                timeS, stepS, finishS, requested, thrustRequestN, vehicle, openSeconds
            )
            nextOffsetM, nextMassKg, fuelKg = integrateStep(
                offsetM, massKg, thrustN, stepS, dragAtOffset, a0M, earthMu, exhaustSpeedMS
            )
        except ValueError as error:
            status = str(error)
            break
        if not isfinite(nextOffsetM) or not isfinite(nextMassKg):
            status = "Nonfinite integrator output"
            break
        endHeightM = referenceHeightM + nextOffsetM
        if not atmosphere.heightsM[0] <= endHeightM <= atmosphere.heightsM[-1]:
            status = "Integrator output outside the drag-table domain"
            break
        offsetM, massKg = nextOffsetM, nextMassKg
        energyJ += powerW * stepS
        fuelAccountKg += fuelKg
        if timeS < mainS:
            mainControl.applyImpulse(thrustN, stepS)
        powerFaults += fault
        minOnAborts += abort
        ignitions += ignition
        onS += stepS * (thrustN > 0.0)
        warmupS += stepS * (actuator.mode == "warmup")
        violationM = max(abs(offsetM) - mission["serviceHalfBandM"], 0.0)
        maxViolationM = max(maxViolationM, violationM)
        if timeS < mainS:
            mainMaxViolationM = max(mainMaxViolationM, violationM)
        violationS += stepS * (violationM > 0)
        elapsedS = timeS + stepS
        if keepTrace:
            trace.append((elapsedS, offsetM, massKg, thrustN, powerW, dragN,
                          violationM, actuator.mode))

    completed = elapsedS == finishS and status == "completed"
    terminalErrorM = offsetM - targetM
    massErrorKg = abs(initialMassKg - massKg - fuelAccountKg)
    servicePass = completed and maxViolationM == 0
    terminalPass = completed and abs(terminalErrorM) <= mission["terminalToleranceM"]
    resourcePass = completed and powerFaults == 0 and minOnAborts == 0 and massErrorKg < 1e-8
    return {
        "status": status,
        "completed": completed,
        "elapsedS": elapsedS,
        "servicePass": servicePass,
        "terminalPass": terminalPass,
        "resourcePass": resourcePass,
        "qualified": servicePass and terminalPass and resourcePass,
        "finalOffsetM": offsetM if completed else None,
        "terminalErrorM": terminalErrorM if completed else None,
        "maxViolationM": maxViolationM,
        "mainMaxViolationM": mainMaxViolationM,
        "violationS": violationS,
        "fuelG": 1000 * fuelAccountKg,
        "energyWh": energyJ / 3600,
        "massErrorKg": massErrorKg,
        "powerFaults": powerFaults,
        "minOnAborts": minOnAborts,
        "ignitions": ignitions,
        "onS": onS,
        "warmupS": warmupS,
        "nominalDragN": mainControl.nominalDragN,
    }, trace
