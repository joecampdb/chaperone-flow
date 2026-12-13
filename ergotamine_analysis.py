"""Rebuild the ergotamine report measurements from the verified source trajectory."""
import csv
import json
from pathlib import Path
import numpy as np
import MDAnalysis as mda
from data_extra import FILES, RAW, HERE
import hashlib

def fit(points, reference, target):
    c = points.mean(axis=0)
    u, _, vt = np.linalg.svd((points-c).T @ (reference-reference.mean(axis=0)))
    rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
    return (target-c) @ rot + reference.mean(axis=0)

def main():
    for file in ["top.pdb", "traj.xtc"]:
        assert hashlib.sha256((RAW / file).read_bytes()).hexdigest() == FILES[file][1]
    universe = mda.Universe(RAW/"top.pdb", RAW/"traj.xtc")
    receptor = universe.select_atoms("protein and name CA")
    lig = universe.select_atoms("resname LIG and not element H")
    oxy = universe.select_atoms("resname ASP and resid 129 and name OD1 OD2")
    nit = lig.elements == "N"
    core = np.isin(lig.names, [f"C{i}" for i in range(1,17)] + ["N1","N2","O1"])
    benzyl = np.isin(lig.names, [f"C{i}" for i in range(27,34)])
    rest = ~(core | benzyl)
    assert [sum(core),sum(rest),sum(benzyl)] == [19,17,7]
    ref = lig.positions.astype(float)
    ref_ca = receptor.positions.astype(float)
    rows = []
    browser = json.loads((HERE/"dist/serotonin.js").read_text().split("=",1)[1].strip().rstrip(";"))
    for ts in universe.trajectory[:84]:
        xyz = lig.positions.astype(float)
        aligned = fit(receptor.positions.astype(float), ref_ca, xyz)
        d2 = ((aligned-ref)**2).sum(axis=1)
        core_aligned = fit(xyz[core],ref[core],xyz)
        distances = np.linalg.norm(oxy.positions[:, None]-xyz[nit][None,:], axis=2)
        a,b = np.unravel_index(distances.argmin(), distances.shape)
        row = dict(frame=ts.frame,asp_O=oxy[a].name,lig_N=lig[nit][b].name,contact_A=distances[a,b],
                   whole_A=np.sqrt(d2.mean()),core_A=np.sqrt(d2[core].mean()),
                   peptide_rest_A=np.sqrt(d2[rest].mean()),benzyl_A=np.sqrt(d2[benzyl].mean()),
                   benzyl_centroid_A=np.linalg.norm((aligned[benzyl]-ref[benzyl]).mean(axis=0)),
                   benzyl_core_fit_A=np.sqrt(((core_aligned[benzyl]-ref[benzyl])**2).sum(axis=1).mean()))
        plotted = browser["frames"][ts.frame]
        np.testing.assert_allclose([row["contact_A"],row["whole_A"]],[plotted["x"],plotted["y"]],atol=1e-5)
        rows.append(row)
    with (HERE/"dist/ergotamine-measurements.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader()
        for row in rows:
            w.writerow({k:round(v,5) if isinstance(v,float) else v for k,v in row.items()})
    for i in [0,11,24,83]:
        print(rows[i])
    print("Medians", {k:np.median([r[k] for r in rows]) for k in rows[0] if k.endswith("_A")})
    print("N atoms",set(r["lig_N"] for r in rows),"benzyl largest",sum(r["benzyl_A"]>max(r["core_A"],r["peptide_rest_A"]) for r in rows[1:]))
if __name__ == "__main__":
    main()
