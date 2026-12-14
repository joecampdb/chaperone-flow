"""Check imported measurements against frozen references (standard library only)."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CUTS = (3., 3.5, 4., 4.5, 5.)


def read_csv(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def frame_map(rows):
    frames = {}
    for row in rows:
        key = row["drug"], row["rep"], int(row["frame"])
        if key in frames:
            raise ValueError(f"Duplicate frame {key}")
        frames[key] = row
    return frames


def match_frames(path, reference, distance_field, tolerance, expected):
    obs, ref = frame_map(read_csv(path/"distances.csv")), frame_map(reference)
    if len(ref)!=expected or obs.keys()!=ref.keys():
        raise ValueError(f"{path}: expected exactly {expected} matching, individually identified frames")
    largest_error = 0.
    for key, row in ref.items():
        diff = abs(float(obs[key]["distance"]) - float(row[distance_field]))
        time = abs(float(obs[key]["ns"]) - float(row["ns"]))
        if not math.isfinite(diff) or not math.isfinite(time) or diff>tolerance or time>1e-6:
            raise ValueError(f"{path}: distance/time mismatch on {key}: {diff} Å, {time} ns")
        largest_error = max(largest_error, diff)
    return largest_error


def count_map(rows):
    counts = {}
    for row in rows:
        key = row["drug"], row["rep"], float(row["cutoff"])
        if key in counts:
            raise ValueError(f"Duplicate count {key}")
        counts[key] = int(row["hits"]), int(row["n"])
    return counts


def match_counts(path, expected):
    actual = count_map(read_csv(path/"occupancies.csv"))
    if expected.keys()!=actual.keys():
        raise ValueError(f"{path}: run or cutoff labels differ")
    for key,count in expected.items():
        if actual[key]!=count:
            raise ValueError(f"{key}: got {actual[key]}, expected {count}")
    return len(expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kras_report", type=Path)
    parser.add_argument("p38_report", type=Path)
    args = parser.parse_args()
    dense = ROOT/"dist"/"kras-pair"/"dense"
    original = count_map(read_csv(dense/"occupancies.csv"))
    if len(original)!=50:
        raise ValueError("Incomplete KRAS reference")
    n = match_counts(args.kras_report, original)
    error = match_frames(args.kras_report, read_csv(dense/"distances.csv"), "distance", 1e-5, 9410)
    print(f"KRAS: {n}/50 count-and-denominator pairs and 9,410 frame IDs/times/distances match; "
          f"maximum distance error {error:.6g} Å.")
    source = read_csv(ROOT/"examples"/"p38"/"source-distances.csv")
    error = match_frames(args.p38_report, source, "distance_A", 2e-4, 64)
    groups = defaultdict(list)
    for r in source:
        groups[r["drug"],r["rep"]].append(float(r["distance_A"]))
    counts = {(drug,rep,c): (sum(x<=c for x in vals),len(vals))
              for (drug,rep),vals in groups.items() for c in CUTS}
    if len(counts)!=20:
        raise ValueError("Incomplete p38 reference")
    n = match_counts(args.p38_report, counts)
    print(f"p38: {n}/20 count-and-denominator pairs and 64 frame IDs/times/distances match raw DTR "
          f"references; maximum XTC-versus-DTR distance error {error:.6g} Å.")


if __name__ == "__main__":
    main()
