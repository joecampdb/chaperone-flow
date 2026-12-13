"""Validate Aurora A loop displacements with Chaperone's native CPU RMSDBlock.

Inputs are the same experimental reference and source-indexed PDBs shown in Flow.
Each native row fits the agreed C-lobe Cα mask and scores a loop or loop segment.
"""
import csv
import json
from pathlib import Path

from blocks.metrics.rmsd import RMSDBlock
from chaperone import ExecutionEngine, PipelineDataHandler, get_settings
from chaperone.data.schema import make_row

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"
RUN = ROOT / "native-aurora-rmsd"
TOLERANCE_A = 0.002  # Exported PDB coordinates are rounded to 0.001 Å.


def prepare_pdb(source, destination, residues):
    """Use original Cα coordinates and identities, ordered by common residue number."""
    trace = {}
    for line in source.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line[21] != "A" or line[12:16].strip() != "CA":
            continue
        residue = int(line[22:26])
        if residue not in residues:
            continue
        if residue in trace or line[26].strip() or line[16].strip() not in ("", "A"):
            raise ValueError(f"Ambiguous Cα identity at {source.name} A{residue}")
        # TPO is part of the kinase chain. Marking its Cα as ATOM preserves the
        # polymer annotation expected by motif_ca without changing its coordinates.
        trace[residue] = "ATOM  " + line[6:]
    if set(trace) != residues:
        raise ValueError(f"{source} missing common Cα residues {sorted(residues-set(trace))}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join([*(trace[i] for i in sorted(trace)), "END", ""]), encoding="ascii")


def main():
    spec = json.loads((DIST / "aurora-selection.json").read_text(encoding="utf-8-sig"))
    fit = spec["fit_resids"]
    groups = spec["groups"]
    if not groups or not fit or set(fit).intersection(groups["loop_A"]):
        raise ValueError("Invalid fit/loop selection")
    residues = set(fit).union(*(set(ids) for ids in groups.values()))
    fit_ids = [f"A{i}" for i in fit]
    inputs = RUN / "inputs"
    reference = inputs / "reference.pdb"
    prepare_pdb(DIST / "aurora-reference.pdb", reference, residues)
    with (DIST / "aurora-measurements.csv").open(encoding="utf-8-sig", newline="") as handle:
        baseline = {}
        for row in csv.DictReader(handle):
            identity = (row["system"], int(row["frame"]))
            if identity in baseline:
                raise ValueError(f"Duplicate source frame {identity}")
            baseline[identity] = row
    inputs_by_id = {}
    data = []
    for (system, frame) in baseline:
        name = f"{system}-{frame}.pdb"
        snapshot = inputs / name
        prepare_pdb(DIST / "frames" / system / f"{frame}.pdb", snapshot, residues)
        for group, ids in groups.items():
            metadata = {"motif": fit_ids, "interface": [f"A{i}" for i in ids]}
            row_id = f"{system}:{frame}:{group}"
            reference_row = make_row("reference", str(reference), design_id=row_id, metadata=metadata)
            frame_row = make_row("snapshot", str(snapshot), design_id=row_id, metadata=metadata)
            reference_row["structures"].extend(frame_row["structures"])
            data.append(reference_row)
            inputs_by_id[row_id] = system, frame, group

    get_settings().CHAPERONE_COMPUTE_BACKEND = "local"
    engine = ExecutionEngine(rundir=RUN / "pipeline", run_args_default={
        "mode": "local", "max_workers": 1, "use_local_gpus": False, "max_retries": 0,
    })
    block = RMSDBlock(alignment_methods=["motif_ca"], rmsd_targets=["interface"],
                      resolve_symmetries=False, select_mask_by_name_pairing=[])
    output = engine.run(block, data=PipelineDataHandler(data))
    native = {}
    comparisons = {(system, frame): {"system": system, "frame": frame} for system, frame in baseline}
    for row in output.to_pandas().to_dict("records"):
        system, frame, group = inputs_by_id.pop(row["design_id"])
        metrics = row["metrics"]
        if isinstance(metrics, str):
            metrics = json.loads(metrics)
        value = float(metrics["rmsd"]["motif_ca_align.interface_rmsd"])
        expected = float(baseline[system, frame][group])
        delta = value - expected
        if not abs(delta) <= TOLERANCE_A:
            raise ValueError(f"{system} frame {frame} {group}: {value} vs {expected}")
        comparisons[system, frame].update({
            "native_"+group: value, "numpy_"+group: expected, "delta_"+group: delta,
        })
        native.setdefault(system, {}).setdefault(frame, {})[group] = value
    if inputs_by_id:
        raise ValueError(f"{len(inputs_by_id)} missing RMSD results")
    csv_path = DIST / "aurora-native.csv"
    temp = csv_path.with_suffix(".csv.tmp")
    with temp.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(next(iter(comparisons.values()))))
        writer.writeheader()
        writer.writerows(comparisons.values())
    temp.replace(csv_path)
    js = DIST / "aurora-native.js"
    temp = js.with_suffix(".js.tmp")
    temp.write_text("window.auroraNative = "+json.dumps(native, allow_nan=False)+";\n", encoding="utf-8")
    temp.replace(js)
    print(f"Validated {len(data)} native RMSDs for {len(baseline)} frames; {len(fit)} common fit Cα atoms.")
    for group in groups:
        print(group, "maximum |native minus NumPy| (Å)",
              max(abs(row["delta_"+group]) for row in comparisons.values()))


if __name__ == "__main__":
    main()
