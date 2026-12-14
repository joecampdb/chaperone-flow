"""Render a local, portable review of a single residue in two ligand ensembles."""
import csv
import json
import re
import shutil
from collections import defaultdict
from html import escape
from pathlib import Path
from statistics import mean
from urllib.parse import urlsplit


HERE = Path(__file__).resolve().parent


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def json_for_script(value):
    # A name or PDB remark is user input, including when it contains an HTML tag.
    return json.dumps(value, ensure_ascii=True, separators=(",", ":")).replace("<", "\\u003c")


def text(value):
    return escape(str(value), quote=True)


def cutoff_label(value):
    return str(float(value))


def format_source(value):
    if isinstance(value, list):
        return ", ".join(format_source(item) for item in value)
    if not isinstance(value, str):
        return text(json.dumps(value, ensure_ascii=False))
    if re.fullmatch(r"10\.\d{4,9}/[^\s<>]+", value):
        return f'<a href="https://doi.org/{text(value)}">{text(value)}</a>'
    if re.fullmatch(r"https?://[^\s<>]+", value) and urlsplit(value).netloc:
        return f'<a href="{text(value)}">{text(value)}</a>'
    return text(value)


def representative_frames(directory):
    """Embed coordinates for direct file:// use. Downloads point to the original PDBs."""
    frames = []
    structures = {}
    examples = defaultdict(dict)
    for row in read_rows(directory / "frames.csv"):
        path = Path(row["pdb"])
        source = (directory / path).resolve()
        if path.is_absolute() or not source.is_relative_to(directory.resolve()) or source.suffix != ".pdb":
            raise ValueError(f"Invalid exported frame path: {path}")
        key = (row["drug"], row["rep"])
        example = row["example"]
        if example not in ("median", "closest", "farthest") or example in examples[key]:
            raise ValueError(f"Unexpected or duplicate representative for {key}: {example}")
        examples[key][example] = len(frames)
        name = path.as_posix()
        if name not in structures:
            structures[name] = source.read_text(encoding="utf-8")
        frames.append({**row, "pdb": name})
    return frames, structures, examples


def sensitivity_table(cutoffs, ligands, runs, values):
    rows = []
    for cutoff in cutoffs:
        groups = [[values[run][cutoff]["percent"] for run in runs if run[0] == drug] for drug in ligands]
        a, b = (mean(group) for group in groups)
        omission_cell = ""
        if all(len(group) > 1 for group in groups):
            # Extreme differences need only the extreme leave-one-run means per group.
            omitted = [[(sum(group) - extreme) / (len(group) - 1)
                        for extreme in (max(group), min(group))] for group in groups]
            omit_a, omit_b = omitted
            omission_cell = f"<td>{omit_a[0]-omit_b[1]:+.1f} to {omit_a[1]-omit_b[0]:+.1f}</td>"
        rows.append(f'<tr><th scope="row">{cutoff_label(cutoff)} Å</th><td>{a:.1f}%</td>'
                    f'<td>{b:.1f}%</td><td>{a-b:+.1f}</td>{omission_cell}</tr>')
    return "".join(rows)


def describe_run_table(runs, values, cutoffs, examples):
    header = "".join(f'<th scope="col">{cutoff_label(c)} Å</th>' for c in cutoffs)
    rows = []
    for key in runs:
        drug, rep = map(text, key)
        cells = []
        for cutoff in cutoffs:
            occ = values[key][cutoff]
            cells.append(f'<td>{occ["percent"]:.1f}%<small>{occ["hits"]} / {occ["n"]}</small></td>')
        links = " · ".join(f'<a href="#frame-{examples[key][kind]+1}" '
                           f'aria-label="{label} frame for {drug}, run {rep}">{label}</a>'
                           for kind, label in (("median", "Median"), ("closest", "Closest"), ("farthest", "Farthest")))
        rows.append(f'<tr><th scope="row">{drug}<small>Run {rep}</small></th>'
                    f'{"".join(cells)}<td class="frame-links">{links}</td></tr>')
    return header, "".join(rows)


def generate_report(output_dir):
    """Consume the versioned CLI tables and write an offline HTML report in-place."""
    directory = Path(output_dir)
    provenance = json.loads((directory / "provenance.json").read_text(encoding="utf-8"))
    runs = [(str(run["ligand"]), str(run["replica"])) for run in provenance["runs"]]
    ligands = list(dict.fromkeys(drug for drug, _ in runs))
    if len(ligands) != 2 or len(set(runs)) != len(runs):
        raise ValueError("Expected exactly two ligand groups with unique run identifiers")
    cutoffs = sorted(float(value) for value in provenance["cutoffs_A"])
    values = defaultdict(dict)
    for row in read_rows(directory / "occupancies.csv"):
        key = (row["drug"], row["rep"])
        cutoff = float(row["cutoff"])
        hits, n = int(row["hits"]), int(row["n"])
        if cutoff in values[key] or n < 1 or not 0 <= hits <= n:
            raise ValueError(f"Invalid occupancy for {key} at {cutoff} Å")
        values[key][cutoff] = {"hits": hits, "n": n, "percent": 100 * hits / n}
    if set(values) != set(runs) or any(set(v) != set(cutoffs) for v in values.values()):
        raise ValueError("Occupancies do not match the runs and cutoffs in provenance.json")
    preferred = min(cutoffs, key=lambda c: abs(c - 4))
    a, b = [mean(values[key][preferred]["percent"] for key in runs if key[0] == drug) for drug in ligands]
    sizes = [sum(key[0] == drug for key in runs) for drug in ligands]
    if min(sizes) == 1:
        caveat = ("At least one ligand has only one trajectory. These percentages describe the supplied runs. "
                  "Between-run variability for a single-run ligand cannot be estimated.")
    else:
        caveat = ("The omission range covers every choice of dropping one run per ligand. "
                  "It measures sensitivity to individual runs and has no assigned confidence level.")
    frames, structures, examples = representative_frames(directory)
    header, body = describe_run_table(runs, values, cutoffs, examples)
    options = "".join(f'<option value="{idx+1}">{text(frame["drug"])} · run {text(frame["rep"])}'
                      f' · {text(frame["example"])} · frame {text(frame["frame"])}</option>'
                      for idx, frame in enumerate(frames))
    n = sum(values[key][preferred]["n"] for key in runs)
    residue = provenance["residue_label"]
    metadata = []
    for field in ("description", "source", "doi", "url"):
        entry = provenance.get(field)
        if entry:
            label = field.upper() if field in {"doi", "url"} else field.capitalize()
            metadata.append(f'<p><strong>{label}</strong> {format_source(entry)}</p>')
    selections = []
    for run in provenance["runs"]:
        pbc = "Yes" if run["periodic"] else "No"
        identity = f'{text(run["residue_name"])} {text(run["residue_id"])}'
        run_source = run.get("doi") or run.get("url") or run.get("source")
        citation = f'<small>{format_source(run_source)}</small>' if run_source else ""
        selections.append(f'<tr><th scope="row">{text(run["ligand"])} · {text(run["replica"])}</th>'
                          f'<td>{identity}{citation}</td><td><code>{text(run["residue_selection"])}</code></td>'
                          f'<td><code>{text(run["ligand_selection"])}</code></td><td>{pbc}</td></tr>')
    params = {
        "title": text(provenance["title"]), "residue": text(residue),
        "first_ligand": text(ligands[0]), "second_ligand": text(ligands[1]),
        "scope_note": f'<p class="scope">{format_source(provenance["notes"])}</p>' if provenance.get("notes") else "",
        "first_count": f'{sizes[0]} {"run" if sizes[0]==1 else "runs"}',
        "second_count": f'{sizes[1]} {"run" if sizes[1]==1 else "runs"}', "count": f"{n:,}",
        "preferred": cutoff_label(preferred), "a_percent": f"{a:.1f}",
        "b_percent": f"{b:.1f}", "gap": f"{a-b:+.1f}", "caveat": text(caveat),
        "sensitivity": sensitivity_table(cutoffs, ligands, runs, values),
        "cutoff_headers": header, "run_rows": body, "metadata": "".join(metadata),
        "selections": "".join(selections), "frame_options": options,
        "omission_header": '<th scope="col">Omit one run per ligand<br>(range, points)</th>' if min(sizes)>1 else '',
        "frames": json_for_script(frames), "structures": json_for_script(structures)
    }
    template = (HERE / "pair_report.html").read_text(encoding="utf-8")
    html = re.sub(r"\{\{(\w+)\}\}", lambda m: str(params[m[1]]), template)
    vendor = directory / "vendor"
    vendor.mkdir(exist_ok=True)
    for name in ("3Dmol-min.js", "3Dmol-LICENSE.txt"):
        shutil.copyfile(HERE / "dist" / "vendor" / name, vendor / name)
    (directory / "index.html").write_text(html, encoding="utf-8")
