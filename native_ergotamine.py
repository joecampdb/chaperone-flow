"""Run the upstream CPU RMSD block on existing Flow frame pairs."""
import csv
import json
from pathlib import Path
from chaperone import ExecutionEngine, PipelineDataHandler, get_settings
from chaperone.data.schema import make_row
from blocks.metrics.rmsd import RMSDBlock

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"
paths = DIST / "frames/serotonin"
reference = paths / "0.pdb"
ligand = {line[12:16].strip() for line in reference.read_text().splitlines() if line.startswith("HETATM")}
core = {f"C{i}" for i in range(1,17)} | {"N1","N2","O1"}
benzyl = {f"C{i}" for i in range(27,34)}
groups = dict(core_A=sorted(core), benzyl_A=sorted(benzyl), peptide_rest_A=sorted(ligand-core-benzyl))
assert len(ligand)==43 and len(groups["peptide_rest_A"])==17
with (DIST/"ergotamine-measurements.csv").open() as handle:
    baseline = {int(row["frame"]): row for row in csv.DictReader(handle)}
assert set(baseline)==set(range(84))
rows = []
for i in baseline:
    def structure(path, name):
        return make_row(name=name,path=str(path),metadata={"ligand":["LIG"]},design_id=f"serotonin-{i}")
    row = structure(reference,"reference")
    row["structures"] += structure(paths/f"{i}.pdb","frame")["structures"]
    rows.append(row)
get_settings().CHAPERONE_COMPUTE_BACKEND="local"
engine = ExecutionEngine(rundir=ROOT/"native-rmsd",run_args_default=dict(mode="local",max_workers=1,max_retries=0,use_local_gpus=False))
block = RMSDBlock(alignment_methods=["ca"],rmsd_targets=["ligand"],resolve_symmetries=False,atom_groups=groups)
output = engine.run(block,data=PipelineDataHandler(rows))
measured = []
for row in output.to_pandas().to_dict("records"):
    i=int(row["design_id"].split("-")[-1])
    metrics = json.loads(row["metrics"]) if isinstance(row["metrics"],str) else row["metrics"]
    m=metrics["rmsd"]
    key="ca_align.ligand_rmsd"
    native={"whole_A":m[key],**{name:m[name][key] for name in groups}}
    record={"frame":i}
    for name,value in native.items():
        expected=float(baseline[i][name])
        record.update({f"native_{name}":value,f"numpy_{name}":expected,f"delta_{name}":value-expected})
        if not abs(value-expected)<=0.0001:
            raise ValueError(f"Frame {i} {name}: {value} vs {expected}")
    measured.append(record)
assert sorted(r["frame"] for r in measured)==list(range(84))
with (DIST/"ergotamine-native-rmsd.csv").open("w",newline="") as handle:
    writer=csv.DictWriter(handle,fieldnames=measured[0])
    writer.writeheader()
    writer.writerows(sorted(measured,key=lambda r:r["frame"]))
print("Maximum absolute differences", {name:max(abs(r["delta_"+name]) for r in measured) for name in native})

# Preserve the offline viewer and source frame IDs; only the RMSD ordinate changes.
native_by_id = {r["frame"]: r["native_whole_A"] for r in measured}
(DIST/"ergotamine-native.js").write_text(
    "window.ergotamineNativeRmsd = " + json.dumps(native_by_id, allow_nan=False) + ";\n",
    encoding="utf-8",
)