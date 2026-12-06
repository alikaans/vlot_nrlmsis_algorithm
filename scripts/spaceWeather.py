"""Load observed space-weather inputs for retrospective MSIS runs."""

import csv
from datetime import date, timedelta
from pathlib import Path

import numpy as np


class SpaceWeather:
    def __init__(self, filePath: Path):
        self.daily = {}
        with filePath.open(encoding="utf-8", newline="") as inputFile:
            for row in csv.DictReader(inputFile):
                day = date.fromisoformat(row["utcDate"])
                if day in self.daily:
                    raise ValueError(f"Duplicate space-weather date {day}")
                self.daily[day] = (
                    float(row["f107Observed"]),
                    float(row["dailyAp"]),
                    tuple(float(row[f"ap{i}"]) for i in range(1, 9)),
                    int(row["status"]),
                )

    def observedFlux(self, day):
        record = self.daily.get(day)
        if record is None or not np.isfinite(record[0]) or record[0] <= 0:
            raise ValueError(f"Missing or invalid observed F10.7 for {day}")
        return record[0]

    def geomagneticRow(self, day):
        record = self.daily.get(day)
        if record is None or record[3] not in (1, 2):
            raise ValueError(f"Definitive geomagnetic data unavailable for {day}")
        if not all(np.isfinite(value) and value >= 0 for value in (record[1], *record[2])):
            raise ValueError(f"Invalid Ap/ap values for {day}")
        return record

    def modelInputs(self, startDay, sampleSeconds, count):
        offsetS = np.arange(count, dtype=np.int64) * sampleSeconds
        utcTimes = np.datetime64(startDay, "s") + offsetS.astype("timedelta64[s]")
        dayNumbers = offsetS // 86400
        binNumbers = offsetS // 10800
        f107 = np.empty(count)
        f107Average = np.empty(count)
        apInputs = np.empty((count, 7))
        for dayNumber in np.unique(dayNumbers):
            day = startDay + timedelta(days=int(dayNumber))
            dayMask = dayNumbers == dayNumber
            f107[dayMask] = self.observedFlux(day - timedelta(days=1))
            f107Average[dayMask] = np.mean([
                self.observedFlux(day + timedelta(days=lag)) for lag in range(-40, 41)
            ])
        for binNumber in np.unique(binNumbers):
            dayNumber = int(binNumber) // 8
            day = startDay + timedelta(days=dayNumber)
            history = []
            for lag in range(20):
                historyDay, timeBin = divmod(int(binNumber) - lag, 8)
                row = self.geomagneticRow(startDay + timedelta(days=historyDay))
                history.append(row[2][timeBin])
            apInputs[binNumbers == binNumber] = (
                self.geomagneticRow(day)[1], *history[:4],
                np.mean(history[4:12]), np.mean(history[12:20]),
            )
        return utcTimes, f107, f107Average, apInputs
