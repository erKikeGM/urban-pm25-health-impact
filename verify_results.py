"""Compare regenerated study tables with the submission snapshot, offline."""
import hashlib
import json
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    results = root / "results/study"
    summary = json.loads((results / "london_study_summary.json").read_text())
    # Run logs include prior-run flags. Compare numerical tables, not those logs.
    tables = [row for row in summary["provenance"]["inputs"] if row["path"].endswith(".csv")]
    if not tables:
        raise SystemExit("No reference tables in the study summary")
    failures = []
    for row in tables:
        path = root / row["path"]
        if not path.is_file():
            failures.append(f"Missing {row['path']}")
        elif hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
            failures.append(f"Changed {row['path']}")
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"Matched {len(tables)} study tables against the reference SHA-256 digests.")
    reference = summary["headline"]["years"]["2023"]["five_causes"]
    print("2023 deaths", reference["deaths"]["display"])
    print("2023 DALYs", reference["daly"]["display"])


if __name__ == "__main__":
    main()
