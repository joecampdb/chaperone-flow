"""Export the displayed atoms and native Chaperone data handler, one row per plotted point."""
import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"


def write_frame(path, data, frame):
    atoms = data.get("pdbAtoms")
    if atoms is None:
        atoms = []
        for label in data["atoms"]:
            residue, number = re.fullmatch(r"([A-Z]{3})(\d+) CA", label).groups()
            atoms.append(dict(name="CA", resname=residue, resid=int(number),
                              chain="A", element="C", hetero=False))
    if len(atoms) != len(frame["xyz"]):
        raise ValueError("Atom count differs from coordinate count")
    lines = [f"REMARK 900 DISPLAY SUBSET FROM SOURCE FRAME {frame['id']}", f"REMARK 900 {data['source']}"]
    for i, (atom, (x, y, z)) in enumerate(zip(atoms, frame["xyz"]), start=1):
        record = "HETATM" if atom["hetero"] else "ATOM"
        lines.append(f"{record:<6}{i:5} {atom['name'][:4]:>4} {atom['resname'][:3]:>3} "
                     f"{atom['chain'][:1]:1}{int(atom['resid']):4}    {x:8.3f}{y:8.3f}{z:8.3f}"
                     f"{1.0:6.2f}{0.0:6.2f}          {atom['element'][:2]:>2}")
    for a, b in data.get("bonds", []):
        lines.append(f"CONECT{a+1:5}{b+1:5}")
    path.write_text("\n".join([*lines, "END", ""]), encoding="ascii")


def main():
    from chaperone import PipelineDataHandler
    from chaperone.data.schema import make_row
    rows = []
    for key in ("adk", "serotonin", "aromatase"):
        data = json.loads((DIST / f"{key}.js").read_text(encoding="utf-8-sig").split("=", 1)[1].strip().rstrip(";"))
        folder = DIST / "frames" / key
        folder.mkdir(exist_ok=True, parents=True)
        for frame in data["frames"]:
            path = folder / f"{frame['id']}.pdb"
            write_frame(path, data, frame)
            metrics = dict(source=data["source"], frame=frame["id"], time_ps=frame["time"],
                           x=frame["x"], y=frame["y"], xlabel=data["xlabel"], ylabel=data["ylabel"],
                           units=data["units"])
            rows.append(make_row(name="trajectory_snapshot", path=path, metrics=metrics,
                                 design_id=f"{key}-{frame['id']}"))
    table = ROOT / "flow-frames.parquet"
    PipelineDataHandler(rows).write_parquet(table)
    loaded = PipelineDataHandler(table)
    assert len(loaded) == len(rows)
    print(f"Verified {len(loaded)} displayed-frame rows in {table.name}")


if __name__ == "__main__":
    main()
