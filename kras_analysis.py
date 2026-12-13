"""Measure KRAS pocket motion in a source-indexed covalent inhibitor trajectory."""
import csv
import json
from pathlib import Path
import numpy as np
from export_frames import write_frame

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "raw" / "kras"
DIST = ROOT / "dist"
REGIONS = {"loop_A": (60,66), "helix_A": (67,76), "wall_A": (92,105)}
EXCLUDE = [(10,17),(30,40),(58,76),(87,105)]
SIDE = {"H95_centroid_A": (95, {"CG","ND1","CD2","CE1","NE2"}),
        "Y96_centroid_A": (96, {"CG","CD1","CD2","CE1","CE2","CZ"}),
        "Q99_centroid_A": (99, {"CD","OE1","NE2"})}


def align(xyz, ref, core):
    center, origin = xyz[core].mean(axis=0), ref[core].mean(axis=0)
    u, _, vt = np.linalg.svd((xyz[core]-center).T @ (ref[core]-origin))
    rot = u @ np.diag([1,1,np.sign(np.linalg.det(u@vt))]) @ vt
    return (xyz-center) @ rot + origin


def save_csv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle,fieldnames=rows[0])
        writer.writeheader()
        for row in rows:
            writer.writerow({k:round(v,6) if isinstance(v,(float,np.floating)) else v for k,v in row.items()})


def build():
    meta=json.loads((RAW/"topology.json").read_text(encoding="utf-8"))
    samples=np.load(RAW/"samples.npz")
    atoms, xyz=meta["atoms"],samples["xyz"]
    frames,times=samples["frame_ids"],samples["times_ps"]
    assert xyz.shape==(len(frames),len(atoms),3)
    assert len(times)==len(frames) and np.all(np.diff(frames)>0) and np.all(np.diff(times)>0)
    assert np.isfinite(xyz).all() and np.isfinite(times).all()
    sg,electrophile=meta["tether"]
    source_bonds={tuple(sorted(map(int,b))) for b in meta["bonds"]}
    assert tuple(sorted((sg,electrophile))) in source_bonds
    assert atoms[sg]["name"]=="SG" and atoms[sg]["resid"]==12 and atoms[electrophile]["element"].upper()=="C"
    chain=atoms[sg]["chain"]
    ligand=[i for i in meta["ligand_indices"] if atoms[i]["element"].upper() not in {"H","D"}]
    assert electrophile in ligand and sg not in ligand
    ca=sorted([i for i,a in enumerate(atoms) if a["chain"]==chain and 1<=a["resid"]<=166
               and a["name"]=="CA" and i not in ligand],key=lambda i:atoms[i]["resid"])
    ids=np.array([atoms[i]["resid"] for i in ca])
    assert len(ids)>145 and len(np.unique(ids))==len(ids)
    core=[i for i in ca if not any(lo<=atoms[i]["resid"]<=hi for lo,hi in EXCLUDE)]
    regions={}
    for name,(lo,hi) in REGIONS.items():
        regions[name]=[i for i in ca if lo<=atoms[i]["resid"]<=hi]
        assert len(regions[name])==hi-lo+1
    side_groups={}
    for name,(resid,names) in SIDE.items():
        ix=[i for i,a in enumerate(atoms) if a["chain"]==chain and a["resid"]==resid and a["name"] in names]
        assert len(ix)==len(names) and {atoms[i]["name"] for i in ix}==names
        side_groups[name]=ix
    extras=[i for i,a in enumerate(atoms) if a["chain"]==chain and a["resid"] in (12,95,96,99)
            and a["element"].upper() not in {"H","D"} and a["name"] not in {"N","C","O","CA"} and i not in ligand]
    selected=ca+ligand+extras
    assert len(selected)==len(set(selected))
    local={a:i for i,a in enumerate(selected)}
    bonds=sorted([sorted([local[a],local[b]]) for a,b in source_bonds
                  if a in local and b in local and (a not in ca or b not in ca)])
    view_atoms=[dict(atoms[i],hetero=i in ligand) for i in selected]
    cuts=[i for i in range(1,len(ca)) if ids[i]!=ids[i-1]+1]
    groups=dict(regions,ligand_A=ligand,fit_core_A=core)
    data=dict(name="KRAS G12C · sotorasib",source=meta["source"],units="Å",
              xlabel="Cys12 covalent bond",ylabel="Switch-II loop RMSD",
              description=(f"{len(frames)} snapshots from one sotorasib-bound KRAS G12C replica. "
              f"X measures the Cys12 SG–inhibitor {atoms[electrophile]['name']} bond; Y measures the Cα RMSD "
              f"of residues 60–66 after fitting {len(core)} KRAS Cα atoms to source frame {frames[0]}. "
              "The fit excludes residues 10–17, 30–40, 58–76 and 87–105 within the 1–166 domain. "
              "Downloads contain the displayed atoms."),
              pdbAtoms=view_atoms, atoms=[f"{a['resname']}{a['resid']}:{a['name']}" for a in view_atoms],
              breaks=cuts,ligandStart=len(ca),ligandEnd=len(ca)+len(ligand),bonds=bonds,frames=[])
    reference=np.asarray(xyz[0],dtype=float)
    frame_dir=DIST/"frames"/"kras"
    frame_dir.mkdir(parents=True,exist_ok=True)
    records=[]
    ca_series=[]
    for frame_id,time,coordinates in zip(frames,times,xyz):
        coords=np.asarray(coordinates,dtype=float)
        nearest=np.linalg.norm(np.diff(coords[ca],axis=0),axis=1)[np.diff(ids)==1]
        if np.any(nearest>5.2) or np.any(nearest<2.4):
            raise ValueError(f"Broken or ambiguously imaged trace at {frame_id}")
        tether=np.linalg.norm(coords[sg]-coords[electrophile])
        aligned=align(coords,reference,core)
        ca_series.append(aligned[ca])
        delta=aligned-reference
        measures={name:np.sqrt(np.square(delta[idx]).sum(axis=1).mean()) for name,idx in groups.items()}
        measures.update({name:np.linalg.norm(delta[idx].mean(axis=0)) for name,idx in side_groups.items()})
        records.append(dict(frame=int(frame_id),time_ps=float(time),tether_A=tether,**measures))
        frame=dict(id=int(frame_id),time=float(time),x=round(tether,5),y=round(measures["loop_A"],5),xyz=coords[selected].round(3).tolist())
        data["frames"].append(frame)
        path=frame_dir/f"{frame_id}.pdb"
        write_frame(path,data,frame)
        written=np.array([[float(line[a:a+8]) for a in (30,38,46)] for line in path.read_text().splitlines()
                          if line.startswith(("ATOM  ","HETATM"))])
        np.testing.assert_allclose(written,coords[selected],atol=.00051,rtol=0)
        np.testing.assert_allclose(np.linalg.norm(written[local[sg]]-written[local[electrophile]]),tether,atol=.002,rtol=0)
    save_csv(DIST/"kras-measurements.csv",records)
    series=np.array(ca_series)
    rmsf=np.sqrt(((series-series.mean(axis=0))**2).sum(axis=2).mean(axis=0))
    rmsf_rows=[dict(resid=int(ids[j]),resname=atoms[i]["resname"],rmsf_A=rmsf[j]) for j,i in enumerate(ca)]
    save_csv(DIST/"kras-rmsf.csv",rmsf_rows)
    (DIST/"kras.js").write_text("window.FLOW['kras'] = "+json.dumps(data,separators=(",",":"),allow_nan=False)+";\n",encoding="utf-8")
    print(f"{len(frames)} verified frames, {len(core)} fit atoms, {len(ligand)} ligand atoms")
    for col in records[0]:
        if col.endswith("_A"):
            vals=[r[col] for r in records]
            print(col,"median/min/max/peak frame",np.median(vals),min(vals),max(vals),frames[np.argmax(vals)])
    for name,(lo,hi) in REGIONS.items():
        sub=[r for r in rmsf_rows if lo<=r["resid"]<=hi]
        print(name,"mean residue CA RMSF",np.mean([r["rmsf_A"] for r in sub]),"top",max(sub,key=lambda r:r["rmsf_A"]))


if __name__=="__main__":
    build()
