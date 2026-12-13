"""Validate core-fitted pocket RMSDs with the installed Chaperone engine.

Run in the project's WSL venv after regenerating the public KRAS frame PDBs.
The metric inputs preserve the viewer PDB atom identities and coordinates,
retaining just receptor Cα atoms and ligand heavy atoms. A separate handler
row per region lets RMSDBlock select that region's Cα atoms by residue ID.
"""
import csv
import json
from pathlib import Path

from blocks.metrics.rmsd import RMSDBlock
from chaperone import ExecutionEngine, PipelineDataHandler, get_settings
from chaperone.data.schema import make_row

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"
RUN = ROOT / "native-kras-rmsd"
REGIONS = {"loop_A": range(60, 67), "helix_A": range(67, 77), "wall_A": range(92, 106)}
EXCLUDED = set(range(10, 18)) | set(range(30, 41)) | set(range(58, 77)) | set(range(87, 106))
TOLERANCE_A = 0.002  # Input PDBs round coordinates to 0.001 Å.


def build_inputs(data):
    inputs = RUN / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    identities = None
    mapped = {}
    start, end = data["ligandStart"], data["ligandEnd"]
    for frame in data["frames"]:
        idx = frame["id"]
        source = DIST / "frames" / "kras" / f"{idx}.pdb"
        records = [s for s in source.read_text().splitlines() if s.startswith(("ATOM  ", "HETATM"))]
        assert len(records) == len(frame["xyz"])
        trace, ligand = records[:start], records[start:end]
        assert ligand and all(s[76:78].strip() not in {"H", "D", ""} for s in ligand)
        assert all(s.startswith("ATOM  ") and s[12:16].strip() == "CA" for s in trace)
        signature = [s[12:27] for s in trace + ligand]
        if identities is None:
            identities = signature
            # The actual frame IDs and the original chain are retained.
            residue_id = {int(s[22:26]): s[21]+str(int(s[22:26])) for s in trace}
            assert len(residue_id) == len(trace)
            ligand_ids = sorted({s[21]+str(int(s[22:26])) for s in ligand})
            assert set(ligand_ids).isdisjoint(residue_id.values())
        else:
            assert signature == identities
        path = inputs / f"{idx}.pdb"
        path.write_text("\n".join(trace + ligand + ["END", ""]))
        mapped[idx] = path
    fit = [contig for resid, contig in residue_id.items() if 1 <= resid <= 166 and resid not in EXCLUDED]
    regions = {name:[residue_id[i] for i in residues] for name, residues in REGIONS.items()}
    assert len(fit) >= 75
    return mapped, fit, regions, ligand_ids


def main():
    payload = (DIST / "kras.js").read_text(encoding="utf-8-sig")
    data = json.loads(payload.split("=", 1)[1].strip().removesuffix(";"))
    with (DIST / "kras-measurements.csv").open(encoding="utf-8-sig", newline="") as handle:
        baseline = {int(row["frame"]): row for row in csv.DictReader(handle)}
    paths, fit, regions, ligand_ids = build_inputs(data)
    assert set(baseline) == set(paths)
    ref = data["frames"][0]["id"]
    rows = []
    for frame, path in paths.items():
        for region, components in regions.items():
            metadata = dict(motif=fit, interface=components, ligand=ligand_ids)
            row_id = f"{frame}_{region}"
            row = make_row("reference", str(paths[ref]), design_id=row_id, metadata=metadata)
            row["structures"].extend(make_row("snapshot", str(path), design_id=row_id,
                                              metadata=metadata)["structures"])
            rows.append(row)
    get_settings().CHAPERONE_COMPUTE_BACKEND = "local"
    engine = ExecutionEngine(rundir=RUN/"pipeline", run_args_default=dict(
        mode="local", max_workers=1, use_local_gpus=False, max_retries=0))
    block = RMSDBlock(alignment_methods=["motif_ca"], rmsd_targets=["interface", "ligand"],
                      select_mask_by_name_pairing=[], resolve_symmetries=False)
    result = engine.run(block, data=PipelineDataHandler(rows))
    checked = {i: {} for i in baseline}
    for row in result.to_pandas().to_dict("records"):
        raw_id, region = row["design_id"].split("_", 1)
        idx = int(raw_id)
        m = row["metrics"]
        m = (json.loads(m) if isinstance(m, str) else m)["rmsd"]
        checked[idx][region] = m["motif_ca_align.interface_rmsd"]
        previous = checked[idx].get("ligand_A")
        lig = m["motif_ca_align.ligand_rmsd"]
        assert previous is None or abs(previous - lig) < 1e-6
        checked[idx]["ligand_A"] = lig
    records = []
    metrics = [*REGIONS, "ligand_A"]
    for frame in baseline:
        row = {"frame":frame}
        for key in metrics:
            actual, expected = checked[frame][key], float(baseline[frame][key])
            diff = actual - expected
            if not abs(diff) <= TOLERANCE_A:
                raise ValueError(f"Frame {frame} {key}: native {actual}, NumPy {expected}")
            row.update({f"native_{key}":actual, f"numpy_{key}":expected, f"delta_{key}":diff})
        records.append(row)
    output = DIST / "kras-native.csv"
    temp = output.with_suffix(".csv.tmp")
    with temp.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
    temp.replace(output)
    print(f"Validated {len(records)} frames using {len(fit)} receptor Cα atoms, reference {ref}.")
    for key in metrics:
        print(key, "maximum absolute difference", max(abs(row[f"delta_{key}"]) for row in records))


if __name__ == "__main__":
    main()
