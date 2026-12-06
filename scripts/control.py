"""Main-mission policies and common final-window settlement."""

from dataclasses import dataclass
from math import sqrt


policyNames = ("periodic", "hysteresis", "predictiveHysteresis")


def orbitGain(axisM, earthMu):
    return 2.0 * axisM * sqrt(axisM / earthMu)


def limitThrust(requestN, vehicle):
    maxThrustN = vehicle["maxThrustN"]
    return min(max(requestN, vehicle["minimumThrottle"] * maxThrustN), maxThrustN)


@dataclass
class MainControl:
    policy: str
    nominalDragN: float
    impulseCreditNs: float = 0.0
    latched: bool = False

    def request(self, timeS, offsetM, ratePerForce, dragN, control):
        if self.policy == "periodic":
            intervalS = control["periodicIntervalS"]
            if timeS % intervalS == 0:
                self.impulseCreditNs += self.nominalDragN * intervalS * control["periodicGain"]
            return self.impulseCreditNs > 0.0
        projectedM = offsetM
        if self.policy == "predictiveHysteresis":
            projectedM -= ratePerForce * dragN * control["predictionS"]
        if projectedM < control["lowerTriggerM"]:
            self.latched = True
        if offsetM > control["upperTriggerM"]:
            self.latched = False
        return self.latched

    def applyImpulse(self, thrustN, stepS):
        if self.policy == "periodic":
            self.impulseCreditNs -= thrustN * stepS


@dataclass
class FinalPlan:
    firstTimeS: int
    requested: list
    remainingOnS: list


def chooseFinalPlan(timeS, stepS, finishS, openSeconds, actuator, vehicle, offsetM,
                    targetM, serviceHalfBandM, ratePerForce, dragN):
    openEndS = timeS - timeS % vehicle["powerCycleS"] + openSeconds
    latestStartS = openEndS - vehicle["warmupS"] - vehicle["minOnS"]
    nodes = range(timeS, finishS, stepS)
    bestRank = None

    for firstRequestS in (timeS, max(timeS, latestStartS), finishS):
        preview = actuator.copy()
        requested = [firstRequestS <= nodeS < openEndS for nodeS in nodes]
        firing = []
        maxThrustN = vehicle["maxThrustN"]
        valid = True
        for nodeS, command in zip(nodes, requested):
            thrustN, _, abort, fault, _ = preview.step(
                nodeS, stepS, finishS, command, maxThrustN, vehicle, openSeconds
            )
            firing.append(thrustN > 0.0)
            valid = valid and not (abort or fault)
        remainingOnS = [0] * (len(firing) + 1)
        for index in range(len(firing) - 1, -1, -1):
            remainingOnS[index] = remainingOnS[index + 1] + stepS * firing[index]
        burnS = remainingOnS[0]
        if burnS:
            desiredN = (dragN * (finishS - timeS) + (targetM - offsetM) / ratePerForce) / burnS
            amplitudeN = limitThrust(desiredN, vehicle)
        else:
            amplitudeN = 0.0
        predictedM = offsetM
        violationM = max(0.0, abs(predictedM) - serviceHalfBandM)
        lastFiringIndex = -1
        for index, on in enumerate(firing):
            predictedM += stepS * ratePerForce * (amplitudeN * on - dragN)
            violationM = max(violationM, abs(predictedM) - serviceHalfBandM)
            if on:
                lastFiringIndex = index
        rank = (not valid, round(violationM, 8), round(abs(predictedM - targetM), 8), -lastFiringIndex)
        if bestRank is None or rank < bestRank:
            bestRank = rank
            bestPlan = FinalPlan(timeS, requested, remainingOnS)
    return bestPlan


def settlementRequest(timeS, finishS, stepS, openSeconds, actuator, vehicle,
                      mission, control, offsetM, targetM, ratePerForce, dragN, plan):
    cycleS = vehicle["powerCycleS"]
    if timeS < finishS - cycleS:
        coastS = cycleS - openSeconds
        adjustedTargetM = min(
            targetM + ratePerForce * dragN * coastS, mission["serviceHalfBandM"]
        )
        errorM = adjustedTargetM - offsetM
        thrustN = dragN + max(errorM, 0.0) / (ratePerForce * control["settlementResponseS"])
        return errorM > control["settlementDeadbandM"], limitThrust(thrustN, vehicle), plan
    if plan is None:
        plan = chooseFinalPlan(timeS, stepS, finishS, openSeconds, actuator, vehicle,
                               offsetM, targetM, mission["serviceHalfBandM"], ratePerForce, dragN)
    index = (timeS - plan.firstTimeS) // stepS
    burnS = plan.remainingOnS[index]
    if burnS:
        thrustN = (dragN * (finishS - timeS) + (targetM - offsetM) / ratePerForce) / burnS
    else:
        thrustN = 0.0
    return plan.requested[index], limitThrust(thrustN, vehicle), plan
