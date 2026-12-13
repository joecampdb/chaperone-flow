"""Build the observed-only PyMOL cartoons used by additional trajectory atlas frames."""
import csv
import json
import numpy as np
from pymol import cmd
from build_cartoons import ASSETS, DIST, ROOT, ca_residues, configure, read_meshes
from export_frames import write_frame
from kras_analysis import EXCLUDE


def cartoon(system, frame, pdb, fit, reference, target, baseline):
    cmd.delete("all")
    cmd.load(str(pdb), "observed")
    ca = ca_residues(cmd,"observed and chain A")
    core = np.stack([ca[r] for r in fit])
    ref = np.stack([reference[r] for r in fit])
    center, origin = core.mean(axis=0), ref.mean(axis=0)
    u, _, vt = np.linalg.svd((core-center).T @ (ref-origin))
    rot = u @ np.diag([1.,1.,np.sign(np.linalg.det(u@vt))]) @ vt
    sites = (np.stack([ca[r] for r in target])-center)@rot+origin
    ref_sites = np.stack([reference[r] for r in target])
    measured = np.sqrt(np.mean(np.sum((sites-ref_sites)**2,axis=1)))
    if abs(measured-baseline)>0.002:
        raise ValueError(f"{system}/{frame}: atlas RMSD {baseline} vs mesh input {measured}")
    cmd.load_coords((cmd.get_coords("observed")-center)@rot+origin,"observed")
    cmd.dss("observed and polymer.protein")
    cmd.hide("everything")
    cmd.show("cartoon","polymer.protein")
    cmd.color("layer_context","all")
    cmd.color("layer_actual",f"chain A and resi {target[0]}-{target[-1]}")
    if system=="kras":
        cmd.color("layer_start","chain A and resi 67-76")
        cmd.color("layer_predicted","chain A and resi 92-105")
        cmd.show("sticks","resn O5Y")
        cmd.color("layer_partner","resn O5Y")
    else:
        cmd.color("layer_partner","chain B")
    meshes=read_meshes(cmd.get_vrml(2))
    layers={k:meshes[k] for k in ("actual","context","partner")}
    if system=="kras":
        layers.update(helix=meshes["start"],wall=meshes["predicted"])
    if not all(layers[k] for k in layers if k!="partner"):
        raise ValueError("Missing expected region")
    if bool(layers["partner"]) != (system=="kras" or "-bound-" in system):
        raise ValueError("Missing or unexpected molecular partner")
    out=ASSETS/"atlas"/system/f"{frame}.js"
    out.parent.mkdir(exist_ok=True,parents=True)
    payload=dict(key="atlas",fold=system,frame=frame,layers=layers,
                 rotation=rot.tolist(),sourceCenter=center.tolist(),referenceCenter=origin.tolist(),
                 regionCoords=sites.tolist(),referenceCoords=ref_sites.tolist())
    tmp=out.with_suffix(".tmp")
    tmp.write_text("window.CARTOON_FRAME="+json.dumps(payload,separators=(",",":"))+";\n",encoding="ascii")
    tmp.replace(out)


def main():
    cmd.reinitialize()
    configure(cmd)
    cmd.load(str(DIST/"systems-1OL5.pdb"),"ref")
    crystal=ca_residues(cmd,"ref and chain A")
    fit=json.loads((DIST/"aurora-selection.json").read_text())["fit_resids"]
    atlas={}
    with (DIST/"aurora-measurements.csv").open() as csvfile:
        for row in csv.DictReader(csvfile):
            atlas.setdefault(row["system"],[]).append(row)
    for system,rows in atlas.items():
        for row in rows:
            frame=int(row["frame"])
            if (ASSETS/"aurora"/system/f"{frame}.js").exists():
                continue
            cartoon(system,frame,DIST/"frames"/system/f"{frame}-backbone.pdb",fit,crystal,
                    list(range(274,300)),float(row["loop_A"]))
    source=ROOT/"raw"/"kras"
    top=json.loads((source/"topology.json").read_text())
    lig=set(top["ligand_indices"])
    data=dict(pdbAtoms=[dict(a,hetero=i in lig) for i,a in enumerate(top["atoms"])],
              bonds=top["bonds"],source=top["source"])
    with (DIST/"kras-measurements.csv").open() as csvfile:
        table={int(r["frame"]):r for r in csv.DictReader(csvfile)}
    cmd.delete("all")
    cmd.load(str(DIST/"frames"/"kras"/"0.pdb"),"ref")
    reference=ca_residues(cmd,"ref and chain A")
    reference_traces=dict(aurora=[crystal[r].tolist() for r in range(274,300)],
                          kras=[reference[r].tolist() for r in range(60,67)])
    (DIST/"atlas-reference.js").write_text(
        "window.atlasReference="+json.dumps(reference_traces,separators=(",",":"))+";\n",encoding="ascii")
    fit=sorted(r for r in reference if 1<=r<=166 and not any(lo<=r<=hi for lo,hi in EXCLUDE))
    with np.load(source/"samples.npz") as archive:
        for frame,coords in zip(archive["frame_ids"],archive["xyz"]):
            frame=int(frame)
            pdb=DIST/"frames"/"kras"/f"{frame}-heavy.pdb"
            write_frame(pdb,data,dict(id=frame,xyz=coords))
            cartoon("kras",frame,pdb,fit,reference,list(range(60,67)),float(table[frame]["loop_A"]))
    print(f"Verified PyMOL atlas cartoons for {len(atlas)} Aurora starts and {len(table)} KRAS endpoints.")


if __name__=="__main__":
    main()
