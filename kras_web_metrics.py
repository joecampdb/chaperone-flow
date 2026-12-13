"""Join the verified Chaperone RMSDs to source IDs for offline presentation."""
import csv
import json
from pathlib import Path
import numpy as np

DIST = Path(__file__).resolve().parent / "dist"


def main():
    data = json.loads((DIST / "kras.js").read_text(encoding="utf-8-sig").split("=", 1)[1].strip().rstrip(";"))
    frames = {f["id"]: f for f in data["frames"]}
    metrics = {}
    names = ["loop", "helix", "wall", "ligand"]
    with (DIST / "kras-native.csv").open(newline="") as handle:
        for row in csv.DictReader(handle):
            index = int(row["frame"])
            if index in metrics:
                raise ValueError(f"Duplicate native result for frame {index}")
            metrics[index] = {name: float(row[f"native_{name}_A"]) for name in names}
            if abs(metrics[index]["loop"] - frames[index]["y"]) > 0.002:
                raise ValueError(f"KRAS native data disagree with plotted Y at frame {index}")
    if set(metrics) != set(frames):
        raise ValueError("Native results and browser data cover different frame IDs")
    # Place the reference loop in each snapshot's coordinate system for the overlay.
    atoms = data["pdbAtoms"][:data["ligandStart"]]
    core = [i for i,a in enumerate(atoms) if not any(lo <= a["resid"] <= hi for lo,hi in
            [(10,17),(30,40),(58,76),(87,105)])]
    loop = [i for i,a in enumerate(atoms) if 60 <= a["resid"] <= 66]
    assert len(core) == 109 and len(loop) == 7
    ref = np.array(frames[0]["xyz"])[core]
    ref_loop = np.array(frames[0]["xyz"])[loop]
    for index, frame in frames.items():
        xyz = np.array(frame["xyz"])
        target = xyz[core]
        u, _, vt = np.linalg.svd((ref-ref.mean(axis=0)).T @ (target-target.mean(axis=0)))
        rotation = u @ np.diag([1,1,np.sign(np.linalg.det(u @ vt))]) @ vt
        overlay = (ref_loop-ref.mean(axis=0)) @ rotation + target.mean(axis=0)
        check = np.sqrt(np.square(overlay-xyz[loop]).sum(axis=1).mean())
        if abs(check-metrics[index]["loop"]) > 0.002:
            raise ValueError(f"Misaligned visual overlay at frame {index}")
        metrics[index]["referenceLoop"] = overlay.round(4).tolist()
    (DIST / "kras-native.js").write_text(
        "window.krasNative = " + json.dumps(metrics, allow_nan=False) + ";\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
