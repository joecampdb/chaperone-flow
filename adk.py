"""Rebuild the browser dataset from the two original MDAnalysisData adk_equilibrium files."""
import hashlib
import json
from pathlib import Path
from urllib.request import urlretrieve

import MDAnalysis as mda
import numpy as np


ROOT = Path(__file__).resolve().parent
RAW = ROOT / "raw" / "adk"
FILES = {
    "adk4AKE.psf": ("8672230", "1aa947d58fb41b6805dc1e7be4dbe65c6a8f4690f0bd7fc2ae03e7bd437085f4"),
    "equilibrium.dcd": ("8672074", "598fcbcfcc425f6eafbe9997238320fcacc6a4613ecce061e1521732bab734bf"),
}


def source_files():
    RAW.mkdir(parents=True, exist_ok=True)
    for name, (file_id, checksum) in FILES.items():
        path = RAW / name
        if not path.exists():
            urlretrieve(f"https://ndownloader.figshare.com/files/{file_id}", path)
        with path.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != checksum:
                raise ValueError(f"Checksum mismatch for {path}. Re-download the source file.")


def main():
    source_files()
    u = mda.Universe(str(RAW / "adk4AKE.psf"), str(RAW / "equilibrium.dcd"))
    ca = u.select_atoms("protein and name CA")
    ids = ca.resids
    lid = (ids >= 122) & (ids <= 159)
    nmp = (ids >= 30) & (ids <= 59)
    core = ~(lid | nmp)
    assert np.array_equal(ids, np.arange(1, 215))
    assert len(u.trajectory) == 4187
    frames = []
    for index in np.linspace(0, len(u.trajectory) - 1, 201).round().astype(int):
        u.trajectory[index]
        xyz = ca.positions.astype(float)
        center = xyz[core].mean(axis=0)
        x = np.linalg.norm(xyz[lid].mean(axis=0) - center)
        y = np.linalg.norm(xyz[nmp].mean(axis=0) - center)
        frames.append(dict(id=int(index), time=int(index) * 240, x=round(x, 4),
                           y=round(y, 4), xyz=xyz.round(4).tolist()))
    source = "https://doi.org/10.6084/m9.figshare.5108170.v1"
    data = dict(name="Adenylate kinase", description=(
        "Apo E. coli adenylate kinase. Distances between geometric centers of Cα atoms: "
        "LID (122–159) and NMP (30–59) relative to CORE (all remaining residues). "
        "201 evenly spaced snapshots from 4,187 deposited frames. Time is elapsed from "
        "the first saved frame at 240 ps per original frame. Trace coordinates are "
        "rounded to 0.0001 Å. Adapted from Seyler & Beckstein (2017), CC BY 4.0."
    ), source=source, xlabel="LID–CORE distance", ylabel="NMP–CORE distance",
        units="Å", atoms=[f"{a.resname}{a.resid} CA" for a in ca], breaks=[], frames=frames)
    target = ROOT / "dist" / "adk.js"
    target.parent.mkdir(exist_ok=True)
    target.write_text("window.FLOW['adk']=" + json.dumps(data, separators=(",", ":")) + ";\n",
                      encoding="utf-8")
    # Verify every exported frame against a fresh coordinate read and recomputed metrics.
    exported = json.loads(target.read_text(encoding="utf-8").split("=", 1)[1].rstrip(";\n"))
    for rec in exported["frames"]:
        u.trajectory[rec["id"]]
        np.testing.assert_allclose(rec["xyz"], ca.positions, atol=0.000051, rtol=0)
        xyz = np.asarray(rec["xyz"])
        center = xyz[core].mean(axis=0)
        for key, group in (("x", lid), ("y", nmp)):
            assert abs(rec[key] - np.linalg.norm(xyz[group].mean(axis=0) - center)) < 0.0002
    print(f"Verified {len(frames)} sampled frames and both observables in {target.name}")


if __name__ == "__main__":
    main()
