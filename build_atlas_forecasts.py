"""Index held-out forecast pairs for the exact MD frames shown on the atlas."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import shutil

import numpy as np

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"
RAW = ROOT / "raw/atlas-forecast"


def read_js(path):
    return json.loads(path.read_text(encoding="utf-8-sig").split("=",1)[1].rstrip(" \r\n;"))


def aligned_pdb(path, fit, ref_core, region):
    from aurora_analysis import rotation
    from kras_forecast_source import crystal_ca
    atoms = crystal_ca(path, "A")
    core = np.stack([atoms[r] for r in fit])
    region_xyz = np.stack([atoms[r] for r in region])
    return (region_xyz-core.mean(axis=0)) @ rotation(core,ref_core) + ref_core.mean(axis=0)


def build_aurora():
    from aurora_analysis import LOOP, crystal_trace, index_kinase
    from build_forecasts import aurora_inputs, forecast
    from forecast_model import Trajectory
    tracks, reference, info = aurora_inputs()
    priors = {p["fold"]:p for p in json.loads((RAW/"aurora-priors.json").read_text())}
    fit = json.loads((DIST/"aurora-selection.json").read_text())["fit_resids"]
    ref_atoms, ref_xyz = crystal_trace()
    ref_index = index_kinase(ref_atoms)
    core = ref_xyz[[ref_index[r] for r in fit]]
    folds = []
    for original in tracks:
        prior = priors[original.key]
        origin = ROOT/"raw/aurora-backbone"/original.key/f"{prior['id']}.pdb"
        shutil.copyfile(origin,DIST/"frames"/original.key/f"{prior['id']}-backbone.pdb")
        xyz = aligned_pdb(origin,fit,core,LOOP)
        target_id = int(original.ids[0])
        target_pdb = origin.with_name(f"{target_id}.pdb")
        np.testing.assert_allclose(aligned_pdb(target_pdb,fit,core,LOOP),original.xyz[0],atol=.0012,rtol=0)
        track = Trajectory(original.key,original.label,original.condition,np.array([xyz,original.xyz[0]]),
            np.array([prior["id"],target_id]),np.array([prior["ns"],original.ns[0]]),np.array([[0,1]]))
        train = [s for s in tracks if s.key != track.key and s.condition == track.condition]
        folds.append(forecast(track,train,reference,info["lagNs"],True))
    return folds


def build_kras():
    from build_forecasts import forecast, kras_inputs
    from forecast_model import Trajectory
    from kras_forecast_source import crystal_ca
    tracks, reference, info = kras_inputs()
    original = next(t for t in tracks if t.key == "kras-fcast-replica1")
    records = json.loads((RAW/"kras-pairs.json").read_text())
    fit = json.loads((ROOT/"raw/kras-forecast/manifest.json").read_text())["fit_resids"]
    crystal = crystal_ca(DIST/"systems-4LYF.pdb","B")
    core = np.stack([crystal[r] for r in fit])
    ids = np.array(sorted(int(key) for key in records["frames"]))
    index = {int(i):j for j,i in enumerate(ids)}
    frame_dir = DIST/"frames"/original.key
    region = range(60,77)
    poses = np.stack([aligned_pdb(frame_dir/f"{i}.pdb",fit,core,region) for i in ids])
    for j, i in enumerate(original.ids):
        if int(i) in index:
            np.testing.assert_allclose(poses[index[int(i)]],original.xyz[j],atol=.0012,rtol=0)
    ns = np.array([records["frames"][str(i)]["ns"] for i in ids])
    pairs = np.array([[index[a],index[b]] for a,b in records["pairs"]])
    np.testing.assert_allclose(ns[pairs[:,1]]-ns[pairs[:,0]],info["lagNs"],atol=.000001,rtol=0)
    track = Trajectory(original.key,original.label,original.condition,poses,ids,ns,pairs)
    train = [s for s in tracks if s.key != track.key]
    return [forecast(track,train,reference,info["lagNs"],False)]


def write_map(aurora_only=False):
    forecasts = read_js(DIST/"forecast-data.js")
    result = {}
    all_folds = [("aurora",fold,False) for fold in forecasts["aurora"]["folds"]]
    for key in (("aurora",) if aurora_only else ("aurora","kras")):
        folds = json.loads((RAW/f"{key}-supplement.json").read_text())
        all_folds.extend((key,fold,True) for fold in folds)
    for key,fold,supplemental in all_folds:
        system = fold["id"] if key == "aurora" else "kras"
        entry = result.setdefault(system,{})
        for row in fold["rows"]:
            assert fold["id"] not in fold["trainIds"]
            origin = key == "kras" and row["startId"] == 0
            point = row["startId"] if origin else row["endId"]
            if point in entry:
                raise ValueError(f"Duplicate source point {system}/{point}")
            fields = ("startId","endId","startNs","endNs","actual","predicted","start","flowError","persistenceError","pdb","backbonePdb")
            start_suffix = "-backbone.pdb" if key == "aurora" else ".pdb"
            start_pdb = f"frames/{fold['id']}/{row['startId']}{start_suffix}"
            assert (DIST/start_pdb).is_file() and (DIST/(row["backbonePdb"] or row["pdb"])).is_file()
            entry[point] = {**{f:row[f] for f in fields},"meshKey":key,"meshFold":fold["id"],
                "role":"origin" if origin else "endpoint","supplemental":supplemental,"trainIds":fold["trainIds"],
                "startPdb":start_pdb}
    sizes = sorted(len(x) for x in result.values())
    assert sizes == [32]*6+([] if aurora_only else [39])
    atlas = {"kras":read_js(DIST/"kras.js")}
    for assignment in (DIST/"aurora.js").read_text().splitlines():
        symbol, value = assignment.split("=",1)
        system = json.loads(symbol[symbol.index("[")+1:symbol.index("]")])
        atlas[system] = json.loads(value.strip().rstrip(";"))
    for name,rows in result.items():
        original = atlas[name]
        assert set(rows) == {int(f["id"]) for f in original["frames"]}
        for frame in original["frames"]:
            row = rows[int(frame["id"])]
            time = row["startNs"] if row["role"] == "origin" else row["endNs"]
            # The shipped Aurora forecasts normalized a float32 picosecond
            # column to nanoseconds before promotion, retaining about 0.02 ps.
            np.testing.assert_allclose(float(frame["time"])/1000,time,atol=.00002,rtol=0)
    dest = DIST/"atlas-forecast-map.js"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text("window.ATLAS_FORECASTS="+json.dumps(result,separators=(",",":"),allow_nan=False)+";\n",encoding="ascii")
    tmp.replace(dest)
    print("Indexed",sum(sizes),"exact atlas comparisons",flush=True)


def meshes(key):
    from build_cartoons import export_fold
    folds = json.loads((RAW/f"{key}-supplement.json").read_text())
    tasks = []
    for fold in folds:
        for chunk in np.array_split(np.arange(len(fold["rows"])),min(4,len(fold["rows"]))):
            tasks.append((key,dict(fold,rows=[fold["rows"][int(i)] for i in chunk]),None))
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(export_fold,tasks))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("operation",choices=["build","meshes","map"])
    cli.add_argument("target",nargs="?",choices=["aurora","kras"])
    args = cli.parse_args()
    if args.operation == "map":
        write_map(aurora_only=args.target=="aurora")
    elif not args.target:
        cli.error("Specify a molecular system.")
    elif args.operation == "meshes":
        meshes(args.target)
    else:
        from threadpoolctl import threadpool_limits
        with threadpool_limits(limits=1):
            result = build_aurora() if args.target == "aurora" else build_kras()
        (RAW/f"{args.target}-supplement.json").write_text(json.dumps(result,separators=(",",":")))
        print(args.target,sum(len(f["rows"]) for f in result),"supplemental comparisons",flush=True)
