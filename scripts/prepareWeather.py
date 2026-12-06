"""Extract the observed columns and date margins from the GFZ text archive."""

import argparse
import csv
import tomllib
from datetime import date, timedelta
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gfzArchive", type=Path)
    parser.add_argument("output", type=Path)
    root = Path(__file__).resolve().parents[1]
    parser.add_argument("--config", type=Path, default=root / "data/config.toml")
    args = parser.parse_args()
    with args.config.open("rb") as configFile:
        config = tomllib.load(configFile)
    durationDays = config["mission"]["mainDays"] + config["mission"]["settlementDays"]
    startDates = [date.fromisoformat(value) for value in config["study"]["windows"].values()]
    dateRanges = [(start - timedelta(days=40), start + timedelta(days=durationDays + 40))
                  for start in startDates]
    columns = ["utcDate", "f107Observed", "dailyAp", *[f"ap{i}" for i in range(1, 9)], "status"]
    rows = []
    with args.gfzArchive.open(encoding="utf-8") as archive:
        for line in archive:
            if not line.strip() or line.startswith("#"):
                continue
            cells = line.split()
            if len(cells) != 28:
                parser.error("Expected the GFZ Kp_ap_Ap_SN_F107 28-field format")
            day = date(*map(int, cells[:3]))
            if any(first <= day <= last for first, last in dateRanges):
                rows.append([day.isoformat(), cells[25], cells[23], *cells[15:23], cells[27]])
    if not rows:
        parser.error("No GFZ rows match the configured windows")
    with args.output.open("x", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


if __name__ == "__main__":
    main()
