"""Bake native PyMOL cartoon meshes for offline forecast comparisons, in world Å."""
import argparse
import base64
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import re
import numpy as np

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"
ASSETS = DIST / "cartoon-assets"
LAYERS = ("context","partner","actual","predicted","start","sample0","sample1","sample2","sample3","sample4")


def pdb_file(key, fold, frame):
    tree = ROOT / "raw" / "aurora-backbone" if key == "aurora" else DIST / "frames"
    return tree / fold / f"{frame}.pdb"


def ca_residues(cmd, selection):
    return {int(a.resi):np.array(a.coord) for a in cmd.get_model(selection+" and name CA").atom if a.alt in ("","A")}


def configure(cmd):
    cmd.set("auto_zoom",0)
    cmd.set_view((1,0,0,0,1,0,0,0,1,0,0,-250,0,0,0,1,600,0))
    settings={"cartoon_sampling":4,"cartoon_loop_quality":7,"cartoon_oval_quality":8,
              "cartoon_tube_quality":8,"cartoon_loop_radius":.33,"cartoon_fancy_helices":0,
              "cartoon_fancy_sheets":0,"cartoon_discrete_colors":1,"stick_radius":.17,
              "stick_quality":5,"valence":0,"max_threads":1}
    for name,value in settings.items():
        cmd.set(name,value)
    for i,layer in enumerate(LAYERS,1):
        cmd.set_color("layer_"+layer,[i%3/2,(i//3)%3/2,(i//9)/2])


def pack(coords,faces):
    if not len(faces): return None
    q=np.rint(coords[faces.reshape(-1)]*100)
    if np.abs(q).max()>32767: raise ValueError("Coordinate overflow")
    q=q.astype("<i2")
    unique,inverse=np.unique(q.view(np.dtype((np.void,6))).ravel(),return_inverse=True)
    if len(unique)>65535: raise ValueError("Index overflow")
    ix=inverse.astype("<u2").reshape(-1,3)
    keep=(ix[:,0]!=ix[:,1])&(ix[:,0]!=ix[:,2])&(ix[:,1]!=ix[:,2])
    return {"p":base64.b64encode(unique.tobytes()).decode(),"i":base64.b64encode(ix[keep].tobytes()).decode()}


def read_meshes(wrl):
    def field(pattern,cols,dtype):
        match=re.search(pattern+r"\s*\[(.*?)\]",wrl,re.S)
        if not match: raise ValueError("Missing VRML "+pattern)
        return np.fromstring(match[1].replace(","," "),sep=" ",dtype=dtype).reshape(-1,cols)
    if wrl.count("IndexedFaceSet")!=1: raise ValueError("Unexpected native VRML shapes")
    coords=field(r"point",3,np.float32)
    faces=field(r"coordIndex",4,np.int32)
    colors=field(r"color",3,np.float32)
    if not np.all(faces[:,3]==-1) or len(coords)!=len(colors): raise ValueError("VRML indices")
    faces=faces[:,:3]
    ids=np.rint(2*colors).astype(np.int8)@np.array([1,3,9],dtype=np.int8)
    tri=ids[faces]
    labels=np.where(tri[:,1]==tri[:,2],tri[:,1],tri[:,0])
    if not np.all((1<=labels)&(labels<=len(LAYERS))): raise ValueError("Unrecognized layer")
    meshes={name:pack(coords,faces[labels==i]) for i,name in enumerate(LAYERS,1)}
    if "geometry Cylinder" in wrl:
        # Native VRML represents each molecular stick as a positioned cylinder.
        # Tessellate those exact primitives for the same indexed-mesh viewer.
        vertices,indices=[],[]
        n=10
        theta=2*np.pi*np.arange(n)/n
        for section in wrl.split("Transform {")[1:]:
            match=re.search(r"translation ([^\n]+)\s+rotation ([^\n]+).*?geometry Cylinder\s*\{\s*radius ([\d.]+)\s*height ([\d.]+)",section,re.S)
            if not match: continue
            center=np.fromstring(match[1],sep=" ")
            x,y,z,angle=np.fromstring(match[2],sep=" ")
            axis=np.array([x,y,z])
            axis/=np.linalg.norm(axis) or 1
            base=np.array([0.,1.,0.])
            along=base*np.cos(angle)+np.cross(axis,base)*np.sin(angle)+axis*(axis@base)*(1-np.cos(angle))
            perp=np.cross(along,[1,0,0] if abs(along[0])<.8 else [0,1,0])
            perp/=np.linalg.norm(perp)
            side=np.cross(along,perp)
            ring=float(match[3])*(np.cos(theta)[:,None]*perp+np.sin(theta)[:,None]*side)
            half=float(match[4])*.5*along
            off=len(vertices)
            vertices.extend(np.vstack([center-half+ring,center+half+ring,[center-half,center+half]]))
            for j in range(n):
                k=(j+1)%n
                indices.extend([[off+j,off+k,off+k+n],[off+j,off+k+n,off+j+n],
                                [off+2*n,off+k,off+j],[off+2*n+1,off+j+n,off+k+n]])
        if len(vertices):
            meshes["partner"]=pack(np.asarray(vertices),np.asarray(indices))
    meshes["samples"]=[meshes.pop(f"sample{i}") for i in range(5)]
    return meshes

def export_row(cmd,key,fold,row,ref_core,fit,residues):
    name=fold["id"]
    cmd.delete("all")
    cmd.load(str(pdb_file(key,name,row["endId"])),"observed",quiet=1)
    ca=ca_residues(cmd,"observed and chain A")
    core=np.stack([ca[r] for r in fit])
    c0,c1=core.mean(axis=0),ref_core.mean(axis=0)
    u,_,v=np.linalg.svd((core-c0).T@(ref_core-c1))
    rot=u@np.diag([1,1,np.sign(np.linalg.det(u@v))])@v
    target=np.stack([ca[r] for r in residues])
    np.testing.assert_allclose((target-c0)@rot+c1,row["actual"],atol=.002,rtol=0)
    cmd.load_coords((cmd.get_coords("observed")-c0)@rot+c1,"observed")
    cmd.dss("observed and polymer.protein",quiet=1)
    region=f"chain A and resi {residues[0]}-{residues[-1]}"
    cmd.hide("everything","observed")
    cmd.show("cartoon","observed and polymer.protein")
    cmd.color("layer_context","observed")
    cmd.color("layer_actual",f"observed and {region}")
    if key=="aurora": cmd.color("layer_partner","observed and chain B")
    else:
        cmd.show("sticks","observed and resn O5Y")
        cmd.color("layer_partner","observed and resn O5Y")
    # Forecast display assignments come exclusively from the initial backbone.
    cmd.load(str(pdb_file(key,name,row["startId"])),"initial",quiet=1)
    cmd.dss("initial and polymer.protein",quiet=1)
    cmd.create("template",f"initial and {region} and name CA")
    cmd.delete("initial")
    entries=[("start",row["start"]),("predicted",row["predicted"])]
    entries.extend((f"sample{i}",pose) for i,pose in enumerate(row["samples"]))
    assert [int(a.resi) for a in cmd.get_model("template").atom]==residues
    for layer,pose in entries:
        obj="obj_"+layer
        cmd.create(obj,"template")
        cmd.load_coords(np.array(pose),obj)
        cmd.hide("everything",obj)
        cmd.set("cartoon_trace_atoms",1,obj)
        cmd.cartoon("automatic",obj)
        cmd.show("cartoon",obj)
        cmd.color("layer_"+layer,obj)
    cmd.delete("template")
    meshes=read_meshes(cmd.get_vrml(2))
    if not all(meshes[n] for n in ("actual","context","start","predicted")) or not all(meshes["samples"]):
        raise ValueError("Empty native cartoon layer")
    if (key!="aurora" or "bound" in name) and not meshes["partner"]: raise ValueError("Missing molecular partner")
    out=ASSETS/key/name/f"{row['endId']}.js"
    out.parent.mkdir(parents=True,exist_ok=True)
    payload=dict(key=key,fold=name,frame=row["endId"],layers=meshes)
    body="window.CARTOON_FRAME="+json.dumps(payload,separators=(",",":"))+";\n"
    tmp=out.with_suffix(".tmp")
    tmp.write_text(body,encoding="ascii")
    tmp.replace(out)
    return len(body)


def export_fold(args):
    key,fold,limit=args
    from pymol import cmd
    cmd.reinitialize()
    configure(cmd)
    aurora=key=="aurora"
    reference=DIST/("systems-1OL5.pdb" if aurora else "systems-4LYF.pdb")
    cmd.load(str(reference),"reference")
    cr=ca_residues(cmd,"reference and chain "+("A" if aurora else "B"))
    spec=(DIST/"aurora-selection.json" if aurora else ROOT/"raw/kras-forecast/manifest.json")
    fit=json.loads(spec.read_text())["fit_resids"]
    residues=list(range(274,300) if aurora else range(60,77) if key=="kras" else range(92,106))
    ref_core=np.stack([cr[r] for r in fit])
    rows=fold["rows"][:limit] if limit else fold["rows"]
    total=sum(export_row(cmd,key,fold,row,ref_core,fit,residues) for row in rows)
    print(key,fold["id"],len(rows),"frames",total,"bytes",flush=True)


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--workers",type=int,default=4)
    cli.add_argument("--limit",type=int)
    cli.add_argument("--fold")
    cli.add_argument("--system")
    args=cli.parse_args()
    data=json.loads((DIST/"forecast-data.js").read_text().split("=",1)[1].rstrip(";\n\r"))
    tasks=[(key,fold,args.limit) for key,d in data.items() for fold in d["folds"]
           if (not args.fold or fold["id"]==args.fold) and (not args.system or key==args.system)]
    if args.workers==1:
        for task in tasks:export_fold(task)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(export_fold,tasks))


if __name__=="__main__":
    main()
