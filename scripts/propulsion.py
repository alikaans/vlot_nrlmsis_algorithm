"""Discrete power windows and propulsion timing."""

from dataclasses import dataclass, replace


@dataclass
class Actuator:
    mode: str = "off"
    elapsedS: int = 0

    def copy(self):
        return replace(self)

    def step(self, timeS, stepS, finishS, requested, thrustRequestN, vehicle, openSeconds):
        remainingS = openSeconds - timeS % vehicle["powerCycleS"]
        capW = vehicle["availablePowerW"] if remainingS >= stepS else 0.0
        nominalW = vehicle["nominalPowerW"]
        minOnS = vehicle["minOnS"]
        warmupS = vehicle["warmupS"]
        abort = False
        fault = False
        ignition = False

        if self.mode == "off":
            ready = self.elapsedS >= vehicle["minOffS"] and capW >= nominalW
            enoughTime = min(remainingS, finishS - timeS) >= warmupS + minOnS
            if requested and ready and enoughTime:
                self.mode, self.elapsedS = "warmup", 0
        elif self.mode == "warmup" and self.elapsedS >= warmupS:
            self.mode, self.elapsedS = "on", 0
            ignition = True
        elif self.mode == "on":
            if capW < nominalW or (not requested and self.elapsedS >= minOnS):
                abort = self.elapsedS < minOnS
                self.mode, self.elapsedS = "cooldown", 0
        elif self.mode == "cooldown" and self.elapsedS >= vehicle["cooldownS"]:
            self.mode, self.elapsedS = "off", 0
            # Rest starts at this node, even if minOffS is zero in a variant.

        thrustN, powerW = 0.0, 0.0
        if self.mode == "warmup":
            powerW = nominalW
        elif self.mode == "on":
            thrustN = thrustRequestN
            powerW = nominalW * (thrustN / vehicle["maxThrustN"])
        if powerW > capW:
            fault = True
            thrustN, powerW = 0.0, 0.0
            self.mode, self.elapsedS = "cooldown", 0
        self.elapsedS += stepS
        return thrustN, powerW, abort, fault, ignition
