"""Compare the occupancy of one residue–ligand contact across two groups of trajectories."""
import argparse
import csv
import hashlib
import json
import math
import os
import tempfile
from contextlib import ExitStack
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.exceptions import NoDataError
from MDAnalysis.lib.distances import minimize_vectors
from MDAnalysis.lib.mdamath import box_volume
from MDAnalysis.topology.tables import SYMB2Z


VERSION = "0.2.0"
RUN_KEYS = {
    "ligand", "replica", "topology", "trajectory", "ligand_selection", "residue_selection",
    "residue_label", "periodic", "start", "stop", "step", "source_frame_offset",
    "source_frame_stride", "time_step_ns", "time_offset_ns", "source", "notes", "doi", "url",
}
METADATA_KEYS = ("source", "notes", "doi", "url", "description")
SAMPLE_FIELDS = ("drug", "rep", "frame", "ns", "distance", "proteinAtom", "ligandAtom")


def required_text(record, key):
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"provide a nonempty string for '{key}'")
    return value.strip()


def integer(record, key, default, minimum):
    value = record.get(key, default)
    if type(value) is not int or value < minimum:
        raise ValueError(f"'{key}' must be an integer >= {minimum}")
    return value


def number(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"'{name}' must be a finite number")
    return float(value)


def read_manifest(path):
    manifest = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(manifest, dict) or type(manifest.get("schema_version")) is not int or manifest["schema_version"] != 1:
        raise ValueError("expected a JSON manifest with schema_version 1")
    unknown = manifest.keys() - {"schema_version", "title", "cutoffs_A", "runs", *METADATA_KEYS}
    if unknown:
        raise ValueError(f"unknown manifest fields: {', '.join(sorted(unknown))}")
    required_text(manifest, "title")
    cuts = manifest.get("cutoffs_A")
    if not isinstance(cuts, list) or not cuts:
        raise ValueError("provide at least one cutoff in cutoffs_A")
    cuts = [number(v, "cutoffs_A") for v in cuts]
    if min(cuts) <= 0 or len(set(cuts)) != len(cuts):
        raise ValueError("cutoffs_A must contain distinct positive distances in angstroms")
    if not isinstance(manifest.get("runs"), list) or not manifest["runs"]:
        raise ValueError("provide a nonempty list of runs")
    labels = set()
    keys = set()
    for index, run in enumerate(manifest["runs"], start=1):
        if not isinstance(run, dict):
            raise ValueError(f"run {index} must be a JSON object")
        unknown = run.keys() - RUN_KEYS
        if unknown:
            raise ValueError(f"run {index}: unknown fields: {', '.join(sorted(unknown))}")
        ligand = required_text(run, "ligand")
        replica = run.get("replica")
        if type(replica) not in (int, str) or not str(replica).strip():
            raise ValueError(f"run {index}: replica must be a nonempty label")
        key = ligand, str(replica).strip()
        if key in keys:
            raise ValueError(f"duplicate run label {key}")
        keys.add(key)
        labels.add(required_text(run, "residue_label"))
        for field in ("ligand_selection", "residue_selection", "topology", "trajectory"):
            required_text(run, field)
        if type(run.get("periodic", True)) is not bool:
            raise ValueError(f"run {index}: periodic must be true or false")
    if len({drug for drug, _ in keys}) != 2:
        raise ValueError("expected exactly two distinct ligand labels")
    if len(labels) != 1:
        raise ValueError("provide one common residue_label across all runs; select its matching residue in each topology")
    return manifest, sorted(cuts), labels.pop()


def digest(path, cache):
    if path not in cache:
        with path.open("rb") as stream:
            cache[path] = hashlib.file_digest(stream, "sha256").hexdigest()
    return cache[path]


def select_heavy(universe, expression):
    group = universe.select_atoms(expression)
    if not len(group) or len(group.residues) != 1:
        raise ValueError(f"'{expression}' selected {len(group.residues)} residues; identify one explicitly")
    try:
        elements = [symbol.strip().capitalize() for symbol in group.elements]
    except NoDataError as exc:
        raise ValueError("supply a topology with explicit atom elements, such as a PDB with element columns") from exc
    if any(symbol not in SYMB2Z and symbol not in ("D", "T") for symbol in elements):
        raise ValueError(f"'{expression}' contains missing/unknown atom elements; resolve them in the topology")
    heavy = group[[i for i, symbol in enumerate(elements) if symbol not in ("H", "D", "T")]]
    if not len(heavy):
        raise ValueError(f"'{expression}' selected no heavy atoms")
    names = heavy.names.tolist()
    if len(set(names)) != len(names):
        raise ValueError(f"'{expression}' has duplicate heavy-atom names; select one alternate location or supply unique atom names")
    if any(not name.isascii() or not 1 <= len(name) <= 4 or any(c.isspace() for c in name) for name in names):
        raise ValueError(f"'{expression}' contains atom names that cannot be represented unambiguously in a PDB")
    return heavy


def checked_box(box):
    if box is None:
        raise ValueError("missing unit cell; provide periodic box data or explicitly set periodic to false")
    box = np.asarray(box, dtype=np.float64)
    if box.shape == (3,):
        box = np.concatenate((box, [90., 90., 90.]))
    if (box.shape != (6,) or not np.isfinite(box).all() or np.any(box[:3] <= 0)
            or np.any(box[3:] <= 0) or np.any(box[3:] >= 180) or box_volume(box) <= 0):
        raise ValueError("invalid periodic cell; expected positive lengths and a nondegenerate set of angles")
    return box


def minimum_image(vectors, box):
    if box is None:
        return vectors
    if np.all(box[3:] == 90):
        return vectors - box[:3] * np.rint(vectors / box[:3])
    return minimize_vectors(vectors.reshape(-1, 3), box).reshape(vectors.shape)


def open_reader(topology, trajectory, run, stack):
    periodic = run.get("periodic", True)
    if trajectory.suffix.lower() == ".npz":
        if run.keys() & {"source_frame_offset", "source_frame_stride", "time_step_ns", "time_offset_ns"}:
            raise ValueError("NPZ inputs already contain source frame IDs and times in ns")
        u = mda.Universe(str(topology))
        stack.callback(u.trajectory.close)
        z = stack.enter_context(np.load(trajectory, allow_pickle=False))
        required = {"xyz", "ids", "ns"}
        if periodic:
            required.add("box")
        if required - set(z.files):
            raise ValueError(f"NPZ is missing {sorted(required - set(z.files))}")
        xyz, ids, ns = z["xyz"], z["ids"], z["ns"]
        boxes = z["box"] if periodic else None
        n = len(ids)
        if (xyz.shape != (n, len(u.atoms), 3) or ids.shape != (n,) or ns.shape != (n,)
                or not np.issubdtype(ids.dtype, np.integer) or np.any(ids < 0)
                or (boxes is not None and boxes.shape not in ((n, 3), (n, 6)))):
            raise ValueError("NPZ frame, time, coordinate, or box shapes do not match the supplied topology")
        def read(i, atom_ids):
            return int(ids[i]), float(ns[i]), xyz[i, atom_ids], boxes[i] if periodic else None
        return u, n, read

    u = mda.Universe(str(topology), str(trajectory), convert_units=True)
    stack.callback(u.trajectory.close)
    origin = integer(run, "source_frame_offset", 0, 0)
    stride = integer(run, "source_frame_stride", 1, 1)
    time_offset = number(run.get("time_offset_ns", 0), "time_offset_ns")
    time_step = run.get("time_step_ns")
    if time_step is not None and number(time_step, "time_step_ns") <= 0:
        raise ValueError("time_step_ns must be positive")
    if time_step is None and not u.trajectory.units.get("time"):
        raise ValueError("trajectory format has no time unit; set time_step_ns (and optionally time_offset_ns)")
    if not u.trajectory.units.get("length"):
        raise ValueError("trajectory format has no declared length unit; supply an angstrom NPZ or a supported MD trajectory")
    def read(i, atom_ids):
        ts = u.trajectory[i]
        time_ns = (i * time_step if time_step is not None else ts.time / 1000.) + time_offset
        return origin + i * stride, time_ns, ts.positions[atom_ids], ts.dimensions if periodic else None
    return u, len(u.trajectory), read


def sample(i, read, atom_ids, receptor, ligand, drug, rep, periodic):
    frame, ns, xyz, raw_box = read(i, atom_ids)
    xyz = np.asarray(xyz, dtype=np.float64)
    if not math.isfinite(ns) or not np.isfinite(xyz).all():
        raise ValueError(f"frame {frame} contains non-finite times or selected coordinates")
    box = checked_box(raw_box) if periodic else None
    r, l = xyz[:len(receptor)], xyz[len(receptor):]
    delta = minimum_image(l[None, :, :] - r[:, None, :], box)
    squared = np.einsum("ijk,ijk->ij", delta, delta)
    ri, li = np.unravel_index(squared.argmin(), squared.shape)
    row = dict(drug=drug, rep=rep, frame=frame, ns=ns, distance=float(np.sqrt(squared[ri, li])),
               proteinAtom=receptor.names[ri], ligandAtom=ligand.names[li])
    return row, (r, l, box, ri, li)


def write_pocket(path, receptor, ligand, pose):
    r, l, box, ri, li = pose
    # Keep the chosen source atoms at their measured minimum-image separation.
    # Center the small local pocket so it fits fixed-width PDB coordinates.
    r_coord = minimum_image(r - r[ri], box)
    l_coord = minimum_image(l - l[li], box) + minimum_image(l[li] - r[ri], box)
    with path.open("w", encoding="ascii", newline="\n") as f:
        f.write("REMARK 950 SELECTED HEAVY ATOMS ONLY. POCKET CENTERED ON CLOSEST RESIDUE ATOM.\n")
        serial = 0
        for atoms, coords, record, chain, resid in ((receptor, r_coord, "ATOM", "A", 1), (ligand, l_coord, "HETATM", "L", 2)):
            resname = str(atoms.resnames[0])
            if len(resname) > 3 or not resname.isascii():
                resname = "RES" if chain == "A" else "LIG"
            for name, el, (x, y, z) in zip(atoms.names, atoms.elements, coords):
                serial += 1
                if serial > 99999 or min(x,y,z) < -999.999 or max(x,y,z) > 9999.999:
                    raise ValueError("selected pocket exceeds PDB representation limits")
                atom = f" {name:<3}" if len(name) < 4 and len(el) == 1 else f"{name:<4}"
                f.write(f"{record:<6}{serial:5d} {atom} {resname:>3} {chain}{resid:4d}    "
                        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {el:>2}\n")
        f.write("END\n")


def check_chemical_identity(group, kind, identities):
    # Number and chain may legitimately differ after an explicit per-run residue mapping.
    name = str(group.resnames[0])
    atoms = tuple(sorted(zip(group.names.tolist(), (symbol.capitalize() for symbol in group.elements))))
    signature = (name, atoms)
    if kind in identities and identities[kind] != signature:
        raise ValueError(f"{kind} has inconsistent residue name or selected heavy-atom names/elements across runs. "
                         "Map the same chemical residue and atom set in each input topology")
    identities[kind] = signature


def analyze_run(run, idx, base, dest, cutoffs, writers, hashes, seen, identities):
    drug, rep = run["ligand"].strip(), str(run["replica"]).strip()
    topology, trajectory = [(base / run[key]).resolve(strict=True) for key in ("topology", "trajectory")]
    thash = digest(trajectory, hashes)
    if thash in seen:
        raise ValueError(f"trajectory bytes duplicate run {seen[thash]}; check replica independence")
    seen[thash] = f"{drug} / {rep}"
    with ExitStack() as stack:
        u, n, read = open_reader(topology, trajectory, run, stack)
        r = select_heavy(u, run["residue_selection"])
        l = select_heavy(u, run["ligand_selection"])
        if r.resindices[0] == l.resindices[0]:
            raise ValueError("ligand and residue selections resolve to the same topology residue")
        check_chemical_identity(r, "target residue", identities)
        check_chemical_identity(l, f"ligand group {drug}", identities)
        atom_ids = np.concatenate((r.indices, l.indices))
        start = integer(run, "start", 0, 0)
        stop = integer(run, "stop", n, 0)
        step = integer(run, "step", 1, 1)
        if stop > n or start >= stop:
            raise ValueError(f"empty or out-of-range slice [{start}:{stop}:{step}] of {n} input frames")
        indices = range(start, stop, step)
        distances = np.empty(len(indices))
        prev_id, prev_ns = -1, -np.inf
        first_id, first_ns = None, None
        min_dt, max_dt = np.inf, -np.inf
        periodic = run.get("periodic", True)
        for j, i in enumerate(indices):
            row, _ = sample(i, read, atom_ids, r, l, drug, rep, periodic)
            if row["ns"] <= prev_ns or row["frame"] <= prev_id:
                raise ValueError(f"non-increasing source frame or time at input frame {i}")
            if j == 0:
                first_id, first_ns = row["frame"], row["ns"]
            else:
                dt = row["ns"] - prev_ns
                min_dt, max_dt = min(min_dt, dt), max(max_dt, dt)
            prev_id, prev_ns = row["frame"], row["ns"]
            distances[j] = row["distance"]
            writers["distances"].writerow(row)
        for cutoff in cutoffs:
            hits = int(np.count_nonzero(distances <= cutoff))
            writers["occupancies"].writerow(dict(drug=drug, rep=rep, cutoff=cutoff, n=len(indices),
                                                hits=hits, percent=100 * hits / len(indices)))
        examples = (("median", np.abs(distances - np.median(distances)).argmin()),
                    ("closest", distances.argmin()), ("farthest", distances.argmax()))
        for example, j in examples:
            row, pose = sample(indices[int(j)], read, atom_ids, r, l, drug, rep, periodic)
            pdb = f"frames/run-{idx:02d}-frame-{row['frame']}.pdb"
            if not (dest / pdb).exists():
                write_pocket(dest / pdb, r, l, pose)
            writers["frames"].writerow(dict(row, example=example, pdb=pdb))
        meta = {k: v for k, v in run.items() if k not in ("topology", "trajectory")}
        meta.update(ligand=drug, replica=rep, n_frames=len(indices), input_frames=n,
                    start=start, stop=stop, step=step, periodic=periodic,
                    first_source_frame=first_id, last_source_frame=prev_id,
                    first_time_ns=first_ns, last_time_ns=prev_ns,
                    min_interval_ns=min_dt if len(indices) > 1 else None,
                    max_interval_ns=max_dt if len(indices) > 1 else None,
                    trajectory_file=trajectory.name, trajectory_sha256=thash,
                    topology_file=topology.name, topology_sha256=digest(topology, hashes),
                    residue_heavy_atoms=len(r), ligand_heavy_atoms=len(l),
                    residue_name=str(r.resnames[0]), residue_id=int(r.resids[0]),
                    ligand_resname=str(l.resnames[0]), ligand_resid=int(l.resids[0]))
        return meta


def compare(path, out):
    manifest, cutoffs, label = read_manifest(path)
    if out.exists():
        raise ValueError(f"output already exists: {out}. Choose a new directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".chaperone-flow-", dir=out.parent) as tmp:
        dest = Path(tmp) / "report"
        (dest / "frames").mkdir(parents=True)
        schemas = {"distances": SAMPLE_FIELDS, "frames": (*SAMPLE_FIELDS, "example", "pdb"),
                   "occupancies": ("drug", "rep", "cutoff", "n", "hits", "percent")}
        runs, hashes, seen, identities = [], {}, {}, {}
        with ExitStack() as files:
            writers = {}
            for name, fields in schemas.items():
                f = files.enter_context((dest / f"{name}.csv").open("w", encoding="utf-8", newline=""))
                writers[name] = csv.DictWriter(f, fieldnames=fields)
                writers[name].writeheader()
            for idx, run in enumerate(manifest["runs"], 1):
                try:
                    runs.append(analyze_run(run, idx, path.parent, dest, cutoffs, writers, hashes, seen, identities))
                except (ValueError, OSError, IndexError, KeyError, mda.exceptions.SelectionError) as exc:
                    raise ValueError(f"run {idx} ({run['ligand']} / {run['replica']}): {exc}") from exc
        provenance = {key: manifest[key] for key in METADATA_KEYS if key in manifest}
        provenance.update(title=manifest["title"], schema_version=1, version=VERSION,
                          mdanalysis_version=mda.__version__, numpy_version=np.__version__,
                          manifest_sha256=digest(path, hashes), residue_label=label,
                          cutoffs_A=cutoffs, distance_unit="angstrom", time_unit="ns", runs=runs)
        (dest / "provenance.json").write_text(json.dumps(provenance, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
        from pair_report import generate_report
        generate_report(dest)
        os.rename(dest, out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="JSON run manifest (schema_version 1). Input paths are relative to this file.")
    parser.add_argument("--out", required=True, type=Path, help="New local directory for the report, frames, CSVs, and provenance.")
    parser.add_argument("--version", action="version", version=f"Chaperone Flow {VERSION}")
    args = parser.parse_args()
    try:
        compare(args.manifest.resolve(), args.out.resolve())
    except (ValueError, OSError) as exc:
        parser.exit(2, f"chaperone-flow: {exc}\n")
    print(f"Open {(args.out / 'index.html').resolve()}")


if __name__ == "__main__":
    main()
