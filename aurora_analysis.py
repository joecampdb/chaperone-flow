"""Compare archived Aurora A trajectories to a common TPX2-bound crystal structure."""
import csv
import json
from pathlib import Path
import numpy as np
from export_frames import write_frame

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"
RAW = ROOT / "raw" / "aurora"
LOOP = list(range(274, 300))
GROUPS = {
    "loop_A": LOOP,
    "segment_274_281_A": list(range(274, 282)),
    "segment_282_290_A": list(range(282, 291)),
    "segment_291_299_A": list(range(291, 300)),
}
FIT_CANDIDATES = list(range(226, 256)) + list(range(301, 345))
REFERENCE = DIST / "systems-1OL5.pdb"


def crystal_trace():
    atoms, xyz = [], []
    for line in REFERENCE.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line[12:16].strip() != "CA":
            continue
        if line[21] != "A" or line[16] not in " A":
            continue
        resid = int(line[22:26])
        atoms.append(dict(name="CA", resid=resid, resname=line[17:20].strip(),
                          chain="A", element="C", hetero=False))
        xyz.append([float(line[k:k+8]) for k in (30, 38, 46)])
    return atoms, np.array(xyz)


def index_kinase(atoms):
    index = {a["resid"]: i for i, a in enumerate(atoms) if a["chain"] == "A" and a["name"] == "CA"}
    for r, name in [(274, "ASP"), (275, "PHE"), (276, "GLY"), (297, "PRO"), (298, "PRO"), (299, "GLU")]:
        assert atoms[index[r]]["resname"] == name, (r, atoms[index[r]])
    assert atoms[index[288]]["resname"] in {"THR", "TPO", "T1P", "T2P"}
    return index


def rotation(current, ref):
    left, _, right = np.linalg.svd((current-current.mean(axis=0)).T @ (ref-ref.mean(axis=0)))
    return left @ np.diag([1, 1, np.linalg.det(left @ right)]) @ right


def save_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        for row in rows:
            writer.writerow({k: round(float(v), 6) if isinstance(v, (float, np.floating)) else v for k,v in row.items()})


def main():
    sources = {(row["condition"], f"clone{row['clone']}"): row
               for row in json.loads((RAW/"files.json").read_text(encoding="utf8"))}
    manifests = {}
    for c in ("bound", "free"):
        topfiles = sorted(RAW.glob(f"{c}_clone*_topology.json"))
        if not topfiles:
            topfiles = [RAW / f"{c}_topology.json"]
        items = json.loads(topfiles[0].read_text(encoding="utf-8"))
        atoms = items["atoms"] if isinstance(items, dict) else items
        for topfile in topfiles[1:]:
            other = json.loads(topfile.read_text(encoding="utf-8"))
            if (other["atoms"] if isinstance(other, dict) else other) != atoms:
                raise ValueError(f"Topology differs among {c} clones")
        keep = [i for i,a in enumerate(atoms) if a["chain"] in {"A","B"} and a["name"] == "CA"]
        trace = [dict(atoms[i], hetero=False) for i in keep]
        manifests[c] = (trace, keep, index_kinase(trace))
    ref_atoms, ref_xyz = crystal_trace()
    ref_ix = index_kinase(ref_atoms)
    fit = sorted(set(FIT_CANDIDATES).intersection(ref_ix, manifests["bound"][2], manifests["free"][2]))
    assert len(fit) >= 50
    selections = {"fit_resids": fit, "groups": GROUPS}
    (DIST / "aurora-selection.json").write_text(json.dumps(selections, indent=1), encoding="utf8")
    # The reference uses the same Cα subset convention as the trajectory PDBs.
    write_frame(DIST/"aurora-reference.pdb", {"pdbAtoms": ref_atoms,"source":"https://www.rcsb.org/structure/1OL5"},
                {"id":"1OL5 chain A","xyz":ref_xyz})
    ref_fit = ref_xyz[[ref_ix[r] for r in fit]]
    ref_loop = ref_xyz[[ref_ix[r] for r in LOOP]]
    outputs, measurements, fluctuations = {}, [], []
    for cond in ("bound","free"):
        atoms, keep, index = manifests[cond]
        loop_ix = [index[r] for r in LOOP]
        fit_ix = [index[r] for r in fit]
        tp = [i for i,a in enumerate(atoms) if a["chain"] == "B"]
        snapshots = sorted(RAW.glob(f"{cond}_clone*.npz"))
        assert snapshots, cond
        for path in snapshots:
            clone = path.stem.split("_",1)[1]
            key = f"aurora-{cond}-{clone}"
            source = "https://osf.io/afg8h/"
            manifest = sources[cond, clone]
            files = np.load(path)
            field = "times_ps" if "times_ps" in files else "time_ps"
            times, frame_ids, samples = files[field], files["frame_ids"], files["xyz"][:,keep]
            assert len(times)==len(samples)==len(frame_ids)>1
            assert np.all(np.diff(times)>0) and np.all(np.diff(frame_ids)>0)
            assert np.isfinite(samples).all() and np.isfinite(times).all()
            frames, aligned_series = [], []
            desc = (f"Cyphers et al., Folding@home project {manifest['project']}, RUN{manifest['run']}, {clone}. "
                    f"Activation-loop residues 274–299, with a common fit to {len(fit)} kinase C-lobe Cα atoms "
                    "in 1OL5 chain A. X is the intraloop Asp274–Thr288 Cα separation. Y is activation-loop Cα RMSD "
                    "relative to 1OL5. The dashed overlay shows that crystal loop in the current frame orientation.")
            dataset = dict(name=f"Aurora A {'+ TPX2' if cond=='bound' else 'without TPX2'} · {clone}", description=desc,
                           source=source, sourceFile=manifest, units="Å", xlabel="Asp274–Thr288 distance", ylabel="Activation loop RMSD",
                           frames=frames, condition=cond, loopIndices=loop_ix, tpx2Indices=tp, pdbAtoms=atoms,
                           atoms=[f"{a['chain']}:{a['resname']}{a['resid']} CA" for a in atoms],
                           breaks=[i for i in range(1,len(atoms)) if atoms[i]['chain']!=atoms[i-1]['chain'] or
                                   atoms[i]['resid']!=atoms[i-1]['resid']+1])
            frame_dir = DIST/"frames"/key
            frame_dir.mkdir(parents=True,exist_ok=True)
            for fid,t,xyz in zip(frame_ids,times,samples):
                xyz = np.asarray(xyz,dtype=float)
                ca_next = np.linalg.norm(np.diff(xyz,axis=0),axis=1)
                consecutive = np.ones(len(ca_next),dtype=bool)
                consecutive[np.asarray(dataset['breaks'],dtype=int)-1] = False
                assert np.all((ca_next[consecutive] > 2.35) & (ca_next[consecutive] < 5.2)), (path.name, fid)
                core = xyz[fit_ix]
                rot = rotation(core, ref_fit)
                aligned = (xyz-core.mean(axis=0)) @ rot + ref_fit.mean(axis=0)
                ref_overlay = (ref_loop-ref_fit.mean(axis=0)) @ rot.T + core.mean(axis=0)
                deltas = ((aligned[loop_ix]-ref_loop)**2).sum(axis=1)
                metrics = {k: float(np.sqrt(deltas[[r-274 for r in group]].mean())) for k,group in GROUPS.items()}
                dist = np.linalg.norm(xyz[index[274]]-xyz[index[288]])
                rec = dict(system=key,condition=cond,clone=clone,frame=int(fid),time_ps=float(t),
                           D274_T288_A=dist,**metrics)
                measurements.append(rec)
                frame = dict(id=int(fid),time=float(t),x=round(float(dist),5),y=round(metrics["loop_A"],5),
                             referenceLoop=ref_overlay.round(4).tolist(),xyz=xyz.round(3).tolist())
                frames.append(frame)
                written = frame_dir/f"{fid}.pdb"
                write_frame(written,dataset,frame)
                lines = (s for s in written.read_text().splitlines() if s.startswith("ATOM  "))
                atom_coords = np.array([[float(s[j:j+8]) for j in (30,38,46)] for s in lines])
                np.testing.assert_allclose(atom_coords, xyz, atol=.000501, rtol=0)
                np.testing.assert_allclose(np.sqrt(((xyz[loop_ix]-ref_overlay)**2).sum(axis=1).mean()),metrics["loop_A"],atol=1e-8)
                aligned_series.append(aligned[loop_ix])
            ensemble = np.array(aligned_series)
            rmsf = np.sqrt(((ensemble-ensemble.mean(axis=0))**2).sum(axis=2).mean(axis=0))
            fluctuations.extend(dict(system=key,condition=cond,clone=clone,resid=r,rmsf_A=float(v))
                                for r,v in zip(LOOP,rmsf))
            outputs[key]=dataset
    if {(r["condition"],r["clone"]) for r in measurements} != set(sources):
        raise ValueError("The export must cover all selected source files")
    clones = {c: {r["clone"] for r in measurements if r["condition"]==c} for c in manifests}
    if clones["bound"] != clones["free"]:
        raise ValueError("Comparison requires balanced source-clone coverage")
    for clone in clones["bound"]:
        grids = [[r["time_ps"] for r in measurements if r["condition"]==c and r["clone"]==clone]
                 for c in ("bound","free")]
        np.testing.assert_allclose(*grids, rtol=0, atol=.5)
    save_csv(DIST/"aurora-measurements.csv",measurements)
    save_csv(DIST/"aurora-rmsf.csv",fluctuations)
    (DIST/"aurora.js").write_text("".join(f"window.FLOW[{json.dumps(k)}] = {json.dumps(v,separators=(',',':'),allow_nan=False)};\n"
                                          for k,v in outputs.items()),encoding="utf8")
    for k,v in outputs.items():
        rmsd = [r['loop_A'] for r in measurements if r['system'] == k]
        rmsf = [r['rmsf_A'] for r in fluctuations if r['system'] == k]
        print(k, len(rmsd), "median loop RMSD", np.median(rmsd), "mean loop residue RMSF", np.mean(rmsf))
    print("fit",len(fit),"exported",len(measurements),"frames")


if __name__=="__main__":
    main()
