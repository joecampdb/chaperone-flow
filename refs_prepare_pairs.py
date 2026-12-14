"""Prepare the distributed ligand-pair fixtures from source-derived coordinates."""
import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
import numpy as np

from ligand_pair_analysis import DTRTrajectoryFile, atoms
from refs_fetch_p38 import CACHE as P38, SOURCE_RUNS, verify_source
from tyr64_dense_fetch import CACHE as KRAS, GRID, ROOT as KRAS_TOP

EXAMPLES = Path(__file__).resolve().parent / "examples"


def write_topology(path, labels, ligand, positions):
    """Use the PDB's 4-column name limit and document aliases from the source CMS."""
    lines, aliases = [], []
    originals = {r[2] for r in labels if r[0] == ligand}
    for i, ((resname, resid, name, element), (x,y,z)) in enumerate(zip(labels, positions, strict=True), 1):
        if len(name) > 4:
            alias = f"{element}Q{len(aliases):02d}"
            if resname != ligand or len(alias) > 4 or alias in originals:
                raise ValueError(f"Cannot map original name {name} into PDB")
            aliases.append(f"REMARK 950 ATOM {i} PDB NAME {alias} SOURCE NAME {name}")
            name = alias
        rec,chain = ("HETATM","L") if resname == ligand else ("ATOM","A")
        lines.append(f"{rec:6}{i:5} {name:<4} {resname:>3} {chain}{resid:4}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{0:6.2f}          {element:>2}")
    path.write_text("\n".join(aliases+lines+["END",""]), encoding="ascii")


def write_manifest(folder, title, notes, sources, runs):
    manifest = dict(schema_version=1, title=title, notes=notes, source=sources,
                    cutoffs_A=[3,3.5,4,4.5,5], runs=runs)
    (folder/"manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False)+"\n", encoding="utf8")


def kras():
    folder = EXAMPLES / "kras"
    folder.mkdir(parents=True, exist_ok=True)
    runs = []
    source = "https://doi.org/10.5281/zenodo.10812233"
    for drug in ("Adagrasib","Sotorasib"):
        for rep in range(1,6):
            name = f"{drug}_KRAS_WT_rep{rep}"
            _, all_labels, ligand = atoms(KRAS_TOP/name)
            keep = [i for i,r in enumerate(all_labels) if r[:2]==("TYR",64) or r[0]==ligand]
            labels = [all_labels[i] for i in keep]
            chunks = {key: [] for key in ("xyz","box","ids","ns")}
            for file in sorted((KRAS/name).glob("frame*.npz")):
                with np.load(file, allow_pickle=False) as z:
                    for key, values in chunks.items():
                        values.append(z[key][:,keep,:] if key=="xyz" else z[key])
            data = {k: np.concatenate(v) for k,v in chunks.items()}
            if len(data["ids"]) != len(GRID) or not np.allclose(data["ns"], GRID, atol=.02, rtol=0):
                raise ValueError(f"Wrong source grid for {name}")
            np.savez_compressed(folder/f"{drug}-{rep}.npz", **data)
            # Each run gets its own matched atom order and first-frame topology.
            pdb = f"{drug}-{rep}.pdb"
            write_topology(folder/pdb, labels, ligand, data["xyz"][0])
            runs.append(dict(ligand=drug, replica=str(rep), topology=pdb, trajectory=f"{drug}-{rep}.npz",
                             ligand_selection=f"chainID L and resname {ligand}",
                             residue_selection="chainID A and resname TYR and resid 64", residue_label="Tyr64",
                             source=source))
    write_manifest(folder, "Wild-type KRAS · Tyr64", "Five deposited runs per ligand, 941 samples per run. "
                   "Tyr64 and ligand heavy atoms only. The 0.20–4.90 µs window uses a 5 ns grid. "
                   "These are molecular simulation contact frequencies in GDP-bound wild-type KRAS.",
                   "Tatu Pantsar and Kari Kopra · CC BY 4.0 · "+source, runs)


def p38():
    folder = EXAMPLES / "p38"
    folder.mkdir(parents=True, exist_ok=True)
    runs = []
    reference = []
    for record, archive, _ in SOURCE_RUNS:
        name = Path(archive).stem
        number, rep = name[4], name.split("Rep")[-1]
        d = P38 / name
        verify_source(d)
        keep, labels, ligand = atoms(d)
        # Some CMS files interleave two pieces of the *same* ligand among
        # protein atoms. Standard PDB readers split discontiguous residues.
        order = sorted(range(len(keep)), key=lambda i: labels[i][0]==ligand)
        keep, labels = [keep[i] for i in order], [labels[i] for i in order]
        if ("MET",109) not in {r[:2] for r in labels}:
            raise ValueError(f"Missing hinge Met109 in {name}")
        with DTRTrajectoryFile(str(d)) as traj:
            xyz, ps, box, angles = traj.read(n_frames=16, atom_indices=keep)
        if len(xyz)!=16 or not np.allclose(ps,np.arange(16)*1000.002,atol=.05,rtol=0):
            raise ValueError(f"Unexpected source clock for {name}")
        if not np.allclose(angles,90,atol=.001):
            raise ValueError("The independent source check assumes an orthorhombic cell")
        residue_ids = [i for i,r in enumerate(labels) if r[:2]==("MET",109)]
        ligand_ids = [i for i,r in enumerate(labels) if r[0]==ligand]
        for fid,(x,b,t) in enumerate(zip(xyz,box,ps,strict=True)):
            diffs = x[residue_ids,None,:].astype(np.float64) - x[ligand_ids]
            diffs -= b*np.round(diffs/b)
            distance = np.linalg.norm(diffs,axis=-1).min()
            reference.append(dict(drug=f"Compound {number}",rep=rep,frame=fid,
                                  ns=float(t)/1000,distance_A=float(distance)))
        pdb = folder/f"{name}.pdb"
        xtc = folder/f"{name}.xtc"
        write_topology(pdb, labels, ligand, xyz[0])
        u = mda.Universe(str(pdb))
        with mda.Writer(str(xtc), n_atoms=len(keep), precision=5) as writer:
            for x,t,b,a in zip(xyz,ps,box,angles,strict=True):
                u.atoms.positions = x
                u.dimensions = np.concatenate((b,a))
                u.trajectory.ts.time = float(t)
                writer.write(u.atoms)
        # Check atom order, timestamps, periodic box and quantization after XTC conversion.
        test = mda.Universe(str(pdb), str(xtc))
        selection = test.select_atoms(f"chainID L and resname {ligand}")
        if len(selection.residues)!=1 or len(selection)!=len(ligand_ids):
            raise ValueError(f"Source-to-PDB ligand grouping differs for {name}")
        for i,ts in enumerate(test.trajectory):
            if (not np.allclose(ts.positions,xyz[i],atol=.0001,rtol=0)
                    or not np.allclose(ts.dimensions,np.r_[box[i],angles[i]],atol=.001)
                    or abs(ts.time-ps[i])>.01):
                raise ValueError(f"XTC round trip differs at {name} frame {i}")
        test.trajectory.close()
        runs.append(dict(ligand=f"Compound {number}", replica=rep, topology=pdb.name, trajectory=xtc.name,
                         ligand_selection=f"chainID L and resname {ligand}",
                         residue_selection="chainID A and resname MET and resid 109", residue_label="Met109",
                         source=f"https://doi.org/10.5281/zenodo.{record}"))
    write_manifest(folder, "p38α kinase · Met109", "Two deposited replicas per ligand. Each excerpt contains the "
                   "first 16 saved frames (0–15.00003 ns) of a much longer simulation. Protein and ligand heavy "
                   "atoms were retained. This short-window transfer test measures geometric proximity and cannot "
                   "establish steady-state occupancy, hydrogen bonding, affinity or residence time.",
                   "Tatu Pantsar and Stefan Laufer · CC BY 4.0 · Zenodo 4572444 and 4561797", runs)
    with (folder/"source-distances.csv").open("w",newline="",encoding="ascii") as f:
        writer = csv.DictWriter(f,fieldnames=reference[0].keys())
        writer.writeheader()
        writer.writerows(reference)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=("kras","p38","both"))
    args = parser.parse_args()
    if args.target in ("kras","both"):
        kras()
    if args.target in ("p38","both"):
        p38()
