"""Read N, CA, C and carbonyl O for the exact sampled Aurora MD frames.

No atoms are placed or reconstructed. The bound peptide receives the same
whole-chain periodic translation as in the source C-alpha analysis.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
from aurora_source import RAW, Ranges, source_atoms

OUT = RAW.parent / "aurora-backbone"
NAMES = ("N", "CA", "C", "O")


def selection(topology, condition):
    ca, ca_indices, _, _ = source_atoms(topology, condition)
    residues = {a["index"]: r for c in topology["chains"] for r in c["residues"]
                for a in r["atoms"] if a["name"] == "CA" and a["element"] == "C"}
    atoms, take = [], []
    for descriptor, ca_i in zip(ca, ca_indices):
        residue = residues[ca_i]
        by_name = {atom["name"]: atom for atom in residue["atoms"]}
        for name in NAMES:
            atom = by_name.get(name)
            if atom is None and name == "O":
                # Nomenclature for the first terminal carboxyl oxygen varies.
                atom = next((by_name[alt] for alt in ("O1", "OC1", "OT1") if alt in by_name), None)
            if atom is None:
                raise ValueError(f"Missing {name} in {descriptor}: {list(by_name)}")
            atoms.append(dict(descriptor, name=name, element=atom["element"]))
            take.append(atom["index"])
    return atoms, np.asarray(take)


def pdb_text(atoms, coords, url, frame, time):
    lines = [f"REMARK 900 Observed MD backbone, HDF5 frame {frame}, {time:.3f} ps",f"REMARK 900 {url}"]
    for serial,(atom,(x,y,z)) in enumerate(zip(atoms, coords),1):
        if serial > 1 and atom["chain"] != atoms[serial-2]["chain"]:
            lines.append("TER")
        element = atom["element"]
        lines.append(f"ATOM  {serial:5d}  {atom['name']:<3s} {atom['resname']:3s} {atom['chain']}{atom['resid']:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {element:>2s}")
    return "\n".join(lines+["TER","END",""])


def extract(row):
    key = f"{row['condition']}_clone{row['clone']}"
    dest = OUT / ("aurora-"+key.replace("_","-"))
    dest.mkdir(parents=True, exist_ok=True)
    cached = np.load(RAW / (key+".npz"))
    ids, times = cached["frame_ids"], cached["times_ps"]
    max_diff = 0.
    with Ranges(row["url"],row["size"]) as stream, h5py.File(stream) as h5:
        atoms, take = selection(json.loads(h5["topology"][0]),row["condition"])
        coords = h5["coordinates"]
        assert coords.attrs["units"] in (b"nanometers","nanometers")
        assert h5["time"].attrs["units"] in (b"picoseconds","picoseconds")
        np.testing.assert_allclose(h5["time"][ids], times, atol=.02,rtol=0)
        chain = np.array([a["chain"] for a in atoms]); ca = np.array([a["name"]=="CA" for a in atoms])
        source_start = take.min()
        for i, (fid,t) in enumerate(zip(ids,times)):
            xyz=coords[fid,source_start:take.max()+1,:][take-source_start].astype(float)*10
            target=cached["xyz"][i]
            if row["condition"]=="bound":
                offset=target[chain[ca]=="B"]-xyz[(chain=="B")&ca]
                np.testing.assert_allclose(offset-offset[0],0.,atol=1.e-4)
                xyz[chain=="B"]+=offset[0]
            error=np.max(np.abs(target-xyz[ca]))
            max_diff=max(max_diff,error)
            if error>1e-4: raise ValueError(f"Different source frame, {key} {fid}: {error}")
            for c in set(chain):
                residues=xyz[chain==c].reshape(-1,4,3)
                lengths=np.linalg.norm(residues[:-1,2]-residues[1:,0],axis=-1)
                if np.any((lengths<1.05)|(lengths>1.75)):
                    raise ValueError(f"Interrupted peptide chain {c}, {key} {fid}")
            txt=pdb_text(atoms,xyz,row["url"],fid,t)
            pdb=dest/f"{fid}.pdb"
            temp=pdb.with_suffix(".tmp")
            temp.write_text(txt,encoding="ascii"); temp.replace(pdb)
        print(f"{key}: {len(ids)} frames, {len(atoms)} atoms/frame, maximum C-alpha discrepancy {max_diff:.8f} A",flush=True)
    return dict(system=dest.name,url=row["url"],frame_ids=ids.tolist(),atom_count=len(atoms),
                max_ca_error_A=max_diff,source_path=row["path"])


def publish(checked):
    """Expose only checked source frames alongside the original C-alpha downloads."""
    for run in checked:
        dest = RAW.parents[1] / "dist" / "frames" / run["system"]
        for fid in run["frame_ids"]:
            text = (OUT / run["system"] / f"{fid}.pdb").read_text(encoding="ascii")
            (dest / f"{fid}-backbone.pdb").write_text(text,encoding="ascii")


if __name__=="__main__":
    if "--publish-existing" in sys.argv:
        publish(json.loads((OUT/"manifest.json").read_text()))
        sys.exit(0)
    manifest=json.loads((RAW/"files.json").read_text())
    OUT.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(max_workers=len(manifest)) as pool:
        checked=list(pool.map(extract,manifest))
    (OUT/"manifest.json").write_text(json.dumps(checked,indent=2),encoding="utf8")
    publish(checked)
