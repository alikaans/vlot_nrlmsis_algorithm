"""Orbit-averaged NRLMSIS densities and tangential drag forces."""

from dataclasses import dataclass

import numpy as np
from pymsis import Variable, calculate


@dataclass
class Atmosphere:
    heightsM: np.ndarray
    utcTimes: np.ndarray
    sampleSeconds: int
    meanDensityKgM3: np.ndarray
    meanTemperatureK: np.ndarray
    logDragN: np.ndarray
    f107: np.ndarray
    f107Average: np.ndarray
    apInputs: np.ndarray

    def dragForce(self, heightM, timeS):
        tableIndex = min(int(timeS // self.sampleSeconds), len(self.utcTimes) - 1)
        return self.dragAtSample(heightM, tableIndex)

    def dragAtSample(self, heightM, tableIndex):
        from math import exp

        firstHeightM = self.heightsM[0]
        spacingM = self.heightsM[1] - firstHeightM
        position = (heightM - firstHeightM) / spacingM
        if not 0 <= position <= len(self.heightsM) - 1:
            raise ValueError(f"Height {heightM:.3f} m outside the drag table")
        lower = min(int(position), len(self.heightsM) - 2)
        lowValue, highValue = self.logDragN[tableIndex, lower:lower + 2]
        return exp(lowValue + (position - lower) * (highValue - lowValue))


def earthRotationAngle(utcTimes):
    """Greenwich mean sidereal angle, with UTC used as UT1."""
    j2000 = np.datetime64("2000-01-01T12:00:00", "s")
    days = (utcTimes - j2000).astype(np.int64) / 86400.0
    centuries = days / 36525.0
    angleDeg = (280.46061837 + 360.98564736629 * days
                + 0.000387933 * centuries**2 - centuries**3 / 38710000.0)
    return np.deg2rad(angleDeg % 360.0)


def sampleGeometry(heightsM, orbit, orbitSamples):
    """Return geodetic coordinates at GMST zero and along-track drag factors."""
    radiusM = orbit["earthRadiusM"] + heightsM[:, None]
    inclination = np.deg2rad(orbit["inclinationDeg"])
    phase = 2 * np.pi * np.arange(orbitSamples) / orbitSamples
    cosPhase, sinPhase = np.cos(phase), np.sin(phase)
    x = radiusM * cosPhase
    y = radiusM * sinPhase * np.cos(inclination)
    z = radiusM * sinPhase * np.sin(inclination)
    cylindricalRadiusM = np.hypot(x, y)
    eccentricitySq = orbit["earthFlattening"] * (2 - orbit["earthFlattening"])
    equatorialRadiusM = orbit["earthRadiusM"]
    latitude = np.arctan2(z, cylindricalRadiusM * (1 - eccentricitySq))
    for _ in range(8):
        primeVerticalM = equatorialRadiusM / np.sqrt(1 - eccentricitySq * np.sin(latitude)**2)
        latitude = np.arctan2(z + eccentricitySq * primeVerticalM * np.sin(latitude),
                              cylindricalRadiusM)
    # This normal projection is also well-defined at the poles.
    altitudeM = (cylindricalRadiusM * np.cos(latitude) + z * np.sin(latitude)
                 - equatorialRadiusM * np.sqrt(1 - eccentricitySq * np.sin(latitude)**2))
    longitude = np.arctan2(y, x) + np.deg2rad(orbit["raanDeg"])
    speedMS = np.sqrt(orbit["earthMu"] / radiusM)
    rotation = orbit["earthRotationRadS"]
    relativeX = -speedMS * sinPhase + rotation * y
    relativeY = speedMS * cosPhase * np.cos(inclination) - rotation * x
    relativeZ = speedMS * cosPhase * np.sin(inclination)
    relativeSpeedMS = np.sqrt(relativeX**2 + relativeY**2 + relativeZ**2)
    alongTrackMS = speedMS - rotation * radiusM * np.cos(inclination)
    dragFactor = 0.5 * orbit["dragCoefficient"] * orbit["areaM2"] * relativeSpeedMS * alongTrackMS
    return longitude, latitude, altitudeM / 1000.0, dragFactor


def buildAtmosphere(config, weather, startDay):
    settings = config["atmosphere"]
    orbit = config["orbit"]
    mission = config["mission"]
    sampleSeconds = settings["sampleSeconds"]
    durationS = (mission["mainDays"] + mission["settlementDays"]) * 86400
    count = durationS // sampleSeconds
    utcTimes, f107, f107Average, apInputs = weather.modelInputs(startDay, sampleSeconds, count)
    heightsM = np.arange(settings["minHeightM"], settings["maxHeightM"] + 1,
                         settings["heightStepM"], dtype=float)
    longitude, latitude, altitudeKm, dragFactor = sampleGeometry(
        heightsM, orbit, settings["orbitSamples"]
    )
    geometryShape = longitude.shape
    siderealAngles = earthRotationAngle(utcTimes)
    meanDensity = np.empty((count, len(heightsM)))
    meanTemperature = np.empty_like(meanDensity)
    logDrag = np.empty_like(meanDensity)
    pointsPerTime = longitude.size
    chunkSize = max(1, 100000 // pointsPerTime)
    for first in range(0, count, chunkSize):
        rows = slice(first, min(first + chunkSize, count))
        timeCount = len(utcTimes[rows])
        shape = (timeCount, *geometryShape)
        fixedLongitude = (np.rad2deg(longitude - siderealAngles[rows, None, None]) + 180) % 360 - 180
        output = calculate(
            np.repeat(utcTimes[rows], pointsPerTime),
            fixedLongitude.ravel(),
            np.broadcast_to(np.rad2deg(latitude), shape).ravel(),
            np.broadcast_to(altitudeKm, shape).ravel(),
            f107s=np.repeat(f107[rows], pointsPerTime),
            f107as=np.repeat(f107Average[rows], pointsPerTime),
            aps=np.repeat(apInputs[rows], pointsPerTime, axis=0),
            version="2.1",
            geomagnetic_activity=-1,
        ).reshape(*shape, len(Variable))
        density = output[..., Variable.MASS_DENSITY]
        temperature = output[..., Variable.TEMPERATURE]
        if not np.all(np.isfinite(density) & (density > 0) & np.isfinite(temperature) & (temperature > 0)):
            raise ValueError("NRLMSIS returned an invalid mass density or temperature")
        meanDensity[rows] = density.mean(axis=2, dtype=float)
        meanTemperature[rows] = temperature.mean(axis=2, dtype=float)
        logDrag[rows] = np.log(np.mean(density * dragFactor, axis=2))
    return Atmosphere(
        heightsM, utcTimes, sampleSeconds, meanDensity, meanTemperature, logDrag,
        f107, f107Average, apInputs,
    )
