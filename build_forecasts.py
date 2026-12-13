"""Rebuild the standalone held-out flow-matching demo from the deposited MD subsets."""
import argparse
import csv
import json
from pathlib import Path
import zlib

import numpy as np
from threadpoolctl import threadpool_limits
from aurora_analysis import ROOT, DIST, LOOP, crystal_trace, index_kinase, rotation
from forecast_model import DisplacementFlow, Trajectory, energy_score, rmsd

N_PATHS = 64


def aurora_inputs():
    raw = ROOT/"raw"/"aurora"
    reference_atoms, reference = crystal_trace()
    ix = index_kinase(reference_atoms)
    fit = json.loads((DIST/"aurora-selection.json").read_text())["fit_resids"]
    ref_core = reference[[ix[r] for r in fit]]
    ref_region = reference[[ix[r] for r in LOOP]]
    tracks = []
    for path in sorted(raw.glob("*_clone*.npz")):
        cond, name = path.stem.split("_")
        atoms = json.loads(path.with_name(path.stem+"_topology.json").read_text())
        index = index_kinase(atoms)
        with np.load(path) as data:
            xyz = data["xyz"].astype(float)
            ns = data["times_ps"]/1000
            ids = data["frame_ids"]
        core, target = xyz[:, [index[r] for r in fit]], xyz[:, [index[r] for r in LOOP]]
        region = np.array([(y-c.mean(axis=0)) @ rotation(c, ref_core)+ref_core.mean(axis=0) for c,y in zip(core,target)])
        pairs = np.column_stack((np.arange(len(ns)-1),np.arange(1,len(ns))))
        condition = "With TPX2" if cond=="bound" else "Without TPX2"
        tracks.append(Trajectory(f"aurora-{cond}-{name}",f"Clone {name[5:]}",condition,region,ids,ns,pairs))
    if len(tracks)!=6:
        raise ValueError("Expected six Aurora source clones")
    with (DIST/"aurora-native.csv").open() as f:
        native = {(r["system"], int(r["frame"])):float(r["native_loop_A"]) for r in csv.DictReader(f)}
    for t in tracks:
        np.testing.assert_allclose(rmsd(t.xyz,ref_region),[native[t.key,int(i)] for i in t.ids],atol=.0001,rtol=0)
    return tracks, ref_region, dict(name="Aurora A ± TPX2", region="Activation loop · residues 274–299",
        source="https://osf.io/afg8h/", referenceName="1OL5", lagNs=12.5,
        residueLabels=[atoms[index[r]]["resname"].title()+str(r) for r in LOOP])


def kras_inputs(helix=False):
    raw = ROOT/"raw"/"kras-forecast"
    ref = np.load(raw/("helix_reference.npy" if helix else "reference.npy"))
    tracks=[]
    for path in sorted(raw.glob("replica*.npz")):
        with np.load(path) as data:
            tracks.append(Trajectory("kras-fcast-"+path.stem,"Replica "+path.stem[7:],
                "Sotorasib-bound",data["helix_xyz" if helix else "xyz"].astype(float),data["frame_ids"],data["times_ps"]/1000,
                data["pair_indices"].astype(int)))
    if len(tracks)<3:
        raise ValueError("Expected at least three independent KRAS trajectories")
    lag=float(np.median(np.concatenate([t.ns[t.pairs[:,1]]-t.ns[t.pairs[:,0]] for t in tracks])))
    if abs(lag-12.)>.03:
        raise ValueError(f"Unexpected KRAS sampling lag: {lag}")
    first=tracks[0]
    source_pdb=DIST/"frames"/first.key/f"{first.ids[0]}.pdb"
    names={int(line[22:26]):line[17:20].strip().title() for line in source_pdb.read_text().splitlines()
           if line.startswith("ATOM  ") and line[21]=="A" and line[12:16].strip()=="CA"}
    resids=range(92,106) if helix else range(60,77)
    return tracks, ref, dict(name="KRAS G12C · α3 wall" if helix else "KRAS G12C · switch II",
        region="α3 pocket wall · residues 92–105" if helix else "Switch II · residues 60–76",
        source="https://zenodo.org/records/3711537",referenceName="4LYF chain B",lagNs=round(lag,6),
        residueLabels=[names[r]+str(r) for r in resids])


def coords(x):
    return x.round(3).tolist()


def scores(rows):
    def average(field):
        vals = [r[field] for r in rows if r[field] is not None]
        return float(np.mean(vals)) if vals else None
    return dict(flow=average("flowError"),persistence=average("persistenceError"),
                energy=average("energy"),persistenceEnergy=average("persistenceError"),
                coverage=average("covered"),n=len(rows),twoFlow=average("twoFlow"),
                twoPersistence=average("twoPersistence"),twoN=sum(r["twoFlow"] is not None for r in rows),
                twoCoverage=average("twoCovered"),empiricalEnergy=average("empiricalEnergy"))


def forecast(track, train, reference, lag, is_aurora):
    if track.key in {t.key for t in train} or any(t.condition!=track.condition for t in train):
        raise ValueError("Invalid held-out split")
    flow=DisplacementFlow(train)
    train_deltas=np.concatenate([t.xyz[t.pairs[:,1]]-t.xyz[t.pairs[:,0]] for t in train])
    next_step=dict(track.pairs.tolist())
    if len(next_step)!=len(track.pairs):
        raise ValueError("Ambiguous physical lag")
    results=[]
    for i,j in track.pairs:
        origin,truth=track.xyz[[i,j]]
        t0,t1=track.ns[[i,j]]
        if not (0 < t1-t0 and abs(t1-t0-lag)<0.03):
            raise ValueError(f"Wrong source lag {t1-t0} in {track.key}")
        seed=zlib.crc32(f"{track.key}/{track.ids[i]}".encode())
        rng=np.random.default_rng(seed)
        def noise():
            return rng.normal(size=(N_PATHS,flow.rank))
        samples=flow.advance(origin[None],noise())
        prediction=samples.mean(axis=0)
        lo,median,hi=np.quantile(rmsd(samples,reference),[.1,.5,.9])
        measured=float(rmsd(truth,reference))
        two_flow=two_persist=two_covered=None
        if j in next_step:
            # All second-step starting poses are generated, never teacher-forced.
            future=flow.advance(samples,noise())
            actual2=track.xyz[next_step[j]]
            two_flow=float(rmsd(future.mean(axis=0),actual2))
            two_persist=float(rmsd(origin,actual2))
            low2,high2=np.quantile(rmsd(future,reference),[.1,.9])
            two_covered=bool(low2<=rmsd(actual2,reference)<=high2)
        end_id=int(track.ids[j])
        pdb=f"frames/{track.key}/{end_id}.pdb"
        if not (DIST/pdb).is_file():
            raise ValueError(f"Missing source-frame coordinates: {pdb}")
        backbone_pdb=f"frames/{track.key}/{end_id}-backbone.pdb" if is_aurora else None
        if backbone_pdb and not (DIST/backbone_pdb).is_file():
            backbone_pdb=None
        viewer=f"index.html#system={track.key}&frame={end_id}&loop=1" if is_aurora else None
        results.append(dict(startId=int(track.ids[i]),endId=end_id,startNs=float(t0),endNs=float(t1),
            actual=coords(truth),start=coords(origin),predicted=coords(prediction),samples=coords(samples[:5]),
            observedRmsd=measured,predictedRmsd=float(median),lo=float(lo),hi=float(hi),
            flowError=float(rmsd(prediction,truth)),persistenceError=float(rmsd(origin,truth)),energy=energy_score(samples,truth),
            covered=bool(lo<=measured<=hi),twoFlow=two_flow,twoPersistence=two_persist,twoCovered=two_covered,
            empiricalEnergy=energy_score(origin+train_deltas,truth),pdb=pdb,viewer=viewer,backbonePdb=backbone_pdb))
    return dict(id=track.key,label=track.label,condition=track.condition,score=scores(results),
                trainIds=[t.key for t in train],rows=results)


def build(key, inputs):
    tracks,ref,dataset=inputs()
    folds=[forecast(t,[s for s in tracks if s.key!=t.key and s.condition==t.condition],
                    ref,dataset["lagNs"],key=="aurora") for t in tracks]
    rows=[r for f in folds for r in f["rows"]]
    dataset.update(folds=folds,score=scores(rows),csv=key+"-forecasts.csv",
        method="64 draws from a conditional flow fitted to lagged displacements in four training-only principal components. Each test trajectory is held out in full. The persistence baseline copies the starting coordinates.")
    with (DIST/dataset["csv"]).open("w",newline="",encoding="utf8") as out:
        skip={"actual","predicted","samples","start"}
        writer=csv.DictWriter(out,["trajectory","condition","trainIds"]+[k for k in rows[0] if k not in skip])
        writer.writeheader()
        for f in folds:
            for row in f["rows"]:
                writer.writerow(dict(trajectory=f["id"],condition=f["condition"],trainIds="|".join(f["trainIds"]),
                                     **{k:v for k,v in row.items() if k not in skip}))
    print(key,json.dumps(dataset["score"]),flush=True)
    return dataset


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--aurora-only",action="store_true",help="Build the Aurora demo before preparing KRAS")
    args=parser.parse_args()
    with threadpool_limits(limits=1):
        result={"aurora":build("aurora",aurora_inputs)}
        if not args.aurora_only:
            result["kras"]=build("kras",kras_inputs)
            result["kras-helix"]=build("kras-helix",lambda:kras_inputs(helix=True))
    tmp=DIST/"forecast-data.js.tmp"
    tmp.write_text("window.FORECASTS="+json.dumps(result,ensure_ascii=True,separators=(",",":"),allow_nan=False)+";\n",encoding="utf8")
    tmp.replace(DIST/"forecast-data.js")


if __name__=="__main__":
    main()
