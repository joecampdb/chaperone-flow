"""Build the two ligand-bound Chaperone Flow examples from pinned file content.

Run with Python 3, NumPy, MDAnalysis, and the four original files in ./raw.
Only the receptor C-alpha trace, ligand heavy atoms, and selected measurement
atoms/cofactor are exported. All coordinates remain in the source orientation.
"""
import hashlib
import json
from pathlib import Path

import MDAnalysis as mda
import numpy as np

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
PROLIF = "https://raw.githubusercontent.com/chemosim-lab/ProLIF/v2.1.0/prolif/data/"
OPENMMDL = "https://raw.githubusercontent.com/wolberlab/OpenMMDL/2fc5289a7e446d1e6c3edfaa437478e2f4f3a8d9/openmmdl/tests/data/in/"
FILES = {
    "top.pdb": (PROLIF, "387ec524c3e82b7c891e9a7aa317222c9651a73ecdb61f67a872a9f87fdaa76a"),
    "traj.xtc": (PROLIF, "fbaa07a24a3550bf85a6dab6435768a1da5b3fde65deb37abf47f1899a0dabdf"),
    "metal_top.pdb": (OPENMMDL, "349d9e70dcf3b1b0d343b9165c7b9a587caa13127fb2d664bf064e47834653b2"),
    "metal_traj_25.dcd": (OPENMMDL, "9454f6843b6f79957e8dd0ca649328d669a48147fb4d687a4fd5c2d94c2904c9"),
}


def pose_rmsd(ca, ligand, ref_ca, ref_ligand):
    """Least-squares receptor fit; preserve the original ligand atom mapping."""
    center = ca.mean(axis=0)
    u, _, vt = np.linalg.svd((ca - center).T @ (ref_ca - ref_ca.mean(axis=0)))
    flip = np.diag([1, 1, np.linalg.det(u @ vt)])
    aligned = (ligand - center) @ u @ flip @ vt + ref_ca.mean(axis=0)
    return np.sqrt(np.square(aligned - ref_ligand).sum(axis=1).mean())


def build(key):
    if key == "serotonin":
        top, traj = "top.pdb", "traj.xtc"
        name = "5-HT1B · ergotamine"
        ligand_sel = "resname LIG and not element H"
        extra_sel = "resid 129 and resname ASP and name CB CG OD1 OD2"
        first = "resid 129 and resname ASP and name OD1 OD2"
        second = "resname LIG and element N"
        xlabel = "Closest Asp129 O–ligand N (Å)"
        description = ("Human serotonin 5-HT1B receptor with ergotamine. X measures the shortest "
                       "distance from Asp129 OD1/OD2 to a ligand nitrogen. Y is the ligand heavy-atom "
                       "RMSD following a receptor Cα fit to frame 0. Only the first continuous segment "
                       "(frames 0–83) of ProLIF's 250-frame XTC is shown; its clock resets after frame "
                       "83 and the packed timestamps differ in scale from the published simulation. "
                       "Source-frame IDs are retained; elapsed times are omitted.")
        source = "https://pmc.ncbi.nlm.nih.gov/articles/PMC8466659/"
        limit = 84
    else:
        top, traj = "metal_top.pdb", "metal_traj_25.dcd"
        name = "Aromatase · letrozole"
        ligand_sel = "resname UNK and not element H"
        extra_sel = "resname HEM and not name H*"
        first = "resname HEM and name FE"
        second = "resname UNK and name N2"
        xlabel = "Heme Fe–letrozole N2 (Å)"
        description = ("CYP19A1 aromatase and letrozole. X measures the heme iron–triazole N2 "
                       "separation (PDB atom serial 7416). Y is the ligand heavy-atom RMSD after "
                       "fitting receptor Cα atoms to frame 0. This is the 25-frame OpenMMDL metal "
                       "test excerpt. Original simulation times are unverified and omitted.")
        source = "https://pmc.ncbi.nlm.nih.gov/articles/PMC11863370/"
        limit = 25
    provenance = {}
    for file in [top, traj]:
        url, expected = FILES[file]
        digest = hashlib.sha256((RAW / file).read_bytes()).hexdigest()
        if digest != expected:
            raise ValueError(f"{file} differs from the verified reference. Source: {url}{file}")
        provenance[file] = {"url": url + file, "sha256": digest}
    universe = mda.Universe(RAW / top, RAW / traj)
    ca = universe.select_atoms("protein and name CA")
    ligand = universe.select_atoms(ligand_sel)
    atoms = ca + ligand + universe.select_atoms(extra_sel)
    a, b = universe.select_atoms(first), universe.select_atoms(second)
    assert len(a) and len(b) and len(ligand) and len(ca)
    ref_ca, ref_lig = ca.positions.astype(float), ligand.positions.astype(float)
    indices = {a.index: i for i, a in enumerate(atoms)}
    bonds = [[indices[i], indices[j]] for i, j in universe.bonds.indices
             if i in indices and j in indices and max(indices[i], indices[j]) >= len(ca)]
    breaks = [i for i in range(1, len(ca)) if ca[i].chainID != ca[i-1].chainID
              or ca[i].resid != ca[i-1].resid + 1]
    breaks.extend(range(len(ca), len(atoms)))
    pdb_atoms = [dict(name=a.name, resname=a.resname, resid=int(a.resid), chain=a.chainID or "A",
                      element=a.element or ("Fe" if a.name == "FE" else a.name[0]),
                      hetero=(a.resname in {"UNK", "LIG", "HEM"})) for a in atoms]
    frames = []
    for ts in universe.trajectory[:limit]:
        x = np.linalg.norm(a.positions[:, None] - b.positions[None, :], axis=2).min()
        y = pose_rmsd(ca.positions.astype(float), ligand.positions.astype(float), ref_ca, ref_lig)
        xyz = np.round(atoms.positions.astype(float), 3)
        frames.append(dict(id=int(ts.frame), time=None, x=round(float(x), 5),
                           y=round(float(y), 5), xyz=xyz.tolist()))
    data = dict(name=name, description=description, source=source, sources=provenance,
                xlabel=xlabel, ylabel="Ligand pose RMSD (Å)", units="Å",
                atoms=[f"{a.resname}{a.resid}:{a.name}" for a in atoms], pdbAtoms=pdb_atoms,
                breaks=breaks, bonds=bonds, ligandStart=len(ca), ligandEnd=len(ca)+len(ligand),
                frames=frames)
    dest = HERE / "dist" / f"{key}.js"
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(f"window.FLOW['{key}'] = " + json.dumps(data, separators=(",", ":"), allow_nan=False)
                    + ";\n", encoding="utf-8")
    # Independent source lookup: check every frame's exported coordinates within
    # the 0.001 Å export precision and recompute X from the exported coordinates.
    for rec in frames:
        universe.trajectory[rec["id"]]
        xyz = np.asarray(rec["xyz"])
        np.testing.assert_allclose(xyz, atoms.positions, atol=0.000501, rtol=0)
        ai, bi = [indices[t.index] for t in a], [indices[t.index] for t in b]
        check = np.linalg.norm(xyz[ai, None] - xyz[None, bi], axis=2).min()
        np.testing.assert_allclose(check, rec["x"], atol=0.002)
    print(f"Verified {limit} {key} frames, {len(ca)} C-alpha atoms, {len(ligand)} ligand atoms.")


if __name__ == "__main__":
    for dataset in ["serotonin", "aromatase"]:
        build(dataset)

