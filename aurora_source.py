"""Extract matched Cα snapshots directly from the Cyphers et al. public HDF5 files."""
import io
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from pathlib import Path

import h5py
import numpy as np
import requests
from MDAnalysis.lib.mdamath import triclinic_vectors
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

RAW = Path(__file__).resolve().parent / "raw" / "aurora"
OSF = "https://api.osf.io/v2/nodes/afg8h/files/osfstorage/"
FOLDERS = {
    "bound": ("11419", "589280269ad5a10201d8c6e0"),
    "free": ("11418", "5891761a6c613b01fdcadea0"),
}
CLONES = (25, 26, 27)
TARGET_TIMES_PS = 100260.0 + np.arange(32) * 12500.0


class Ranges(io.RawIOBase):
    """Seekable public OSF file for h5py, with a small cache for HDF5 metadata."""

    def __init__(self, url, size):
        self.session = requests.Session()
        retries = Retry(total=3, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
        self.session.mount("https://", HTTPAdapter(max_retries=retries))
        with self.session.get(url, headers={"Range": "bytes=0-0"}, stream=True, timeout=30) as response:
            response.raise_for_status()
            self.url = response.url
        self.size = size
        self.pos = 0

    def seekable(self):
        return True

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, self.size)[whence] + offset
        return self.pos

    def tell(self):
        return self.pos

    @lru_cache(maxsize=128)
    def fetch(self, start, stop):
        with self.session.get(self.url, headers={"Range": f"bytes={start}-{stop-1}"}, timeout=45) as response:
            response.raise_for_status()
            expected = f"bytes {start}-{stop-1}/{self.size}"
            content = response.content
            if (response.status_code != 206 or response.headers.get("Content-Range") != expected
                    or len(content) != stop - start):
                raise IOError(f"Invalid HTTP range reply for {expected}")
            return content

    def readinto(self, buffer):
        data = self.read(len(buffer))
        buffer[:len(data)] = data
        return len(data)

    def read(self, size=-1):
        start = self.pos
        self.pos = self.size if size < 0 else min(self.size, start + size)
        if self.pos <= start:
            return b""
        if self.pos - start > 262144:
            return self.fetch(start, self.pos)
        block = 65536
        first = (start // block) * block
        data = b"".join(self.fetch(i, min(i + block, self.size)) for i in range(first, self.pos, block))
        return data[start-first:self.pos-first]

    def close(self):
        self.fetch.cache_clear()
        self.session.close()
        super().close()


def discover():
    rows = []
    for condition, (project, folder) in FOLDERS.items():
        url = OSF + folder + "/?page%5Bsize%5D=100"
        names = {f"run0-clone{clone}.h5": clone for clone in CLONES}
        selected = {}
        while url and len(selected) < len(CLONES):
            response = requests.get(url, timeout=30)
            response.raise_for_status()
            info = response.json()
            for entry in info["data"]:
                metadata = entry["attributes"]
                if metadata["name"] in names:
                    clone = names[metadata["name"]]
                    selected[clone] = dict(
                        condition=condition, project=project, run=0, clone=clone,
                        url=entry["links"]["download"], size=metadata["size"],
                        hashes=metadata["extra"]["hashes"], path=metadata["materialized_path"],
                    )
            url = info["links"]["next"]
        if set(selected) != set(CLONES):
            raise ValueError(f"Missing source clone for {project}")
        rows.extend(selected[clone] for clone in CLONES)
    return rows


def source_atoms(top, condition):
    atoms, keep = [], []
    chemistry = {"Mg_residues": 0, "MOL_elements": []}
    for chain in top["chains"]:
        residues = chain["residues"]
        for residue in residues:
            if residue["name"] == "MG":
                chemistry["Mg_residues"] += 1
            if residue["name"] == "MOL":
                chemistry["MOL_elements"].append(dict(Counter(a["element"] for a in residue["atoms"])))
        ca = [(r, a) for r in residues for a in r["atoms"] if a["name"] == "CA" and a["element"] == "C"]
        if not ca:
            continue
        label = {266: "A", 43: "B"}[len(ca)]
        for residue, atom in ca:
            atoms.append(dict(name="CA", resname=residue["name"], resid=residue["resSeq"], chain=label, element="C"))
            keep.append(atom["index"])
    chains = np.array([a["chain"] for a in atoms])
    expected_counts = {"A": 266, "B": 43} if condition == "bound" else {"A": 266}
    assert Counter(chains) == expected_counts
    expected = {274: "ASP", 275: "PHE", 276: "GLY", 287: "THR", 288: "THR", 297: "PRO", 298: "PRO", 299: "GLU"}
    found = {a["resid"]: a["resname"] for a in atoms if a["chain"] == "A" and a["resid"] in expected}
    assert found == expected
    return atoms, np.array(keep), chains, chemistry


def image_complex(xyz, chains, lengths, angles):
    kinase_mask, peptide_mask = chains == "A", chains == "B"
    shifts = np.array(list(product((-1, 0, 1), repeat=3)))
    for coordinates, length, angle in zip(xyz, lengths, angles):
        box = triclinic_vectors(np.r_[length, angle], dtype=np.float64)
        diff = coordinates[kinase_mask].mean(axis=0) - coordinates[peptide_mask].mean(axis=0)
        nearest = np.rint(diff @ np.linalg.inv(box)).astype(int)
        candidates = (shifts + nearest) @ box
        distances = np.linalg.norm(candidates - diff, axis=1)
        coordinates[peptide_mask] += candidates[distances.argmin()]
        pair_distances = np.linalg.norm(
            coordinates[kinase_mask][:, None, :] - coordinates[peptide_mask][None, :, :], axis=-1
        )
        if pair_distances.min() > 15:
            raise ValueError("Could not image intact TPX2 next to the kinase")


def sample(row, inspect=False):
    with Ranges(row["url"], row["size"]) as file, h5py.File(file, "r") as h5:
        coords = h5["coordinates"]
        topology = json.loads(h5["topology"][0])
        atoms, keep, chains, chemistry = source_atoms(topology, row["condition"])
        print(row["condition"], row["clone"], coords.shape, chemistry, flush=True)
        if inspect:
            return dict(coords_shape=coords.shape, chemistry=chemistry)
        assert coords.attrs["units"] in ("nanometers", b"nanometers")
        assert h5["time"].attrs["units"] in ("picoseconds", b"picoseconds")
        # The physical time grid is shared. A missing stored frame shifts later
        # HDF5 indices in one clone, so derive frame IDs from each source time array.
        all_times = h5["time"][:].astype(float)
        ids = [int(np.argmin(np.abs(t - all_times))) for t in TARGET_TIMES_PS]
        np.testing.assert_allclose(all_times[ids], TARGET_TIMES_PS, atol=0.02, rtol=0)
        first, last = int(keep.min()), int(keep.max()) + 1
        xyz = np.array([coords[i, first:last, :][keep - first] for i in ids], dtype=float) * 10
        for chain in set(chains):
            steps = np.linalg.norm(np.diff(xyz[:, chains == chain], axis=1), axis=-1)
            if steps.max() > 5:
                raise ValueError("A source protein chain requires periodic reconstruction")
        if row["condition"] == "bound":
            image_complex(xyz, chains, h5["cell_lengths"][ids] * 10, h5["cell_angles"][ids])
        ident = f"{row['condition']}_clone{row['clone']}"
        times = all_times[ids]
        np.savez_compressed(RAW / f"{ident}.npz", frame_ids=ids, times_ps=times, xyz=xyz)
        (RAW / f"{ident}_topology.json").write_text(json.dumps(atoms))
        return dict(row, frame_ids=ids, times_ps=times.tolist(), coords_shape=coords.shape,
                    number_of_atoms=len(keep), chemistry=chemistry)


if __name__ == "__main__":
    RAW.mkdir(exist_ok=True, parents=True)
    manifest = RAW / "files.json"
    if not manifest.exists():
        manifest.write_text(json.dumps(discover(), indent=2))
    rows = json.loads(manifest.read_text())
    if "--inspect" in sys.argv:
        for row in rows:
            sample(row, inspect=True)
    else:
        with ProcessPoolExecutor(max_workers=6) as pool:
            result = list(pool.map(sample, rows))
        (RAW / "samples.json").write_text(json.dumps(result, indent=2))
