"""Write the local Aurora A report from the checked native and source-frame tables."""
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"
groups = ["segment_274_281_A", "segment_282_290_A", "segment_291_299_A"]

def link(row, label):
    return f'<a href="index.html#system={row.system}&amp;frame={int(row.frame)}&amp;loop=1">{label}</a>'


def main():
    measurements = pd.read_csv(DIST / "aurora-measurements.csv")
    native = pd.read_csv(DIST / "aurora-native.csv")
    frames = measurements.merge(native, on=["system","frame"], validate="one_to_one")
    assert len(frames) == len(native) == len(measurements)
    rmsf = pd.read_csv(DIST / "aurora-rmsf.csv")
    data = frames.groupby(["condition","clone"]).median(numeric_only=True)
    data["rmsf_A"] = rmsf.groupby(["condition","clone"]).rmsf_A.mean()
    summary = data.groupby(level="condition").median()
    with_t, without = summary.loc["bound"], summary.loc["free"]
    keys = data.loc["bound"].index
    assert set(keys) == set(data.loc["free"].index)
    descriptions = []
    for clone in keys:
        cells = []
        for condition in ["bound","free"]:
            subset = frames.loc[(frames.condition == condition) & (frames.clone == clone)]
            typical = subset.loc[(subset.native_loop_A-subset.native_loop_A.median()).abs().idxmin()]
            median = data.loc[(condition,clone),"native_loop_A"]
            cells += [f"<td>{median:.2f}</td><td>"+link(typical,f"Frame {int(typical.frame)}")+"</td>"]
        descriptions.append("<tr><td>"+str(clone).replace("clone","")+"</td>"+"".join(cells)+"</tr>")
    error = native.filter(regex=r"^delta_").abs().max().max()
    fit = len(json.loads((DIST/"aurora-selection.json").read_text())["fit_resids"])
    print("Loop medians, RMSFs, segments and internal separation\n",data.to_string())
    print("Condition medians\n",summary.to_string())
    print("time bounds",frames.groupby(["condition","clone"]).time_ps.agg(["min","max","size"]))
    stem = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Aurora A activation loop · Chaperone Flow</title><link rel="stylesheet" href="kras-report.css"></head>
<body><header class="report-mast"><span>Chaperone <em>Flow</em> &nbsp; / &nbsp; Matched MD comparison</span><nav aria-label="Primary"><a href="forecast.html">Forecasts</a><a href="index.html">Trajectories</a><a href="systems.html">Structures</a></nav></header>
<h1>Aurora A’s activation loop with and without TPX2</h1>
<p><!-- FINDING --> Median Cα RMSD for residues 274–299 was <b>{with_t.native_loop_A:.2f} Å with TPX2</b> and <b>{without.native_loop_A:.2f} Å without</b>, taking the median within each trajectory and then across trajectories. Both conditions use the same TPX2-bound crystal reference.</p>
<h2>Compare the actual frames</h2><p>Each link opens the sampled frame closest to that trajectory’s median RMSD. Green shows the activation loop. Use the reference overlay to compare it with its aligned crystal position. The two conditions share plot axes.</p>
<div class="table"><table><thead><tr><th>Clone</th><th>With TPX2 (Å)</th><th>Inspect</th><th>Without TPX2 (Å)</th><th>Inspect</th></tr></thead><tbody>{''.join(descriptions)}</tbody></table></div>
<h2>Where the loop changes</h2><p><!-- SEGMENTS --></p>
<p>As a separate check on flexibility, mean per-residue Cα fluctuation about each trajectory’s own average was <b>{with_t.rmsf_A:.2f} Å with TPX2</b> and <b>{without.rmsf_A:.2f} Å without</b> (medians across clones). RMSD measures displacement from one crystal conformation. This fluctuation measure captures variation within each sampled trajectory.</p>
<p class="method"><b>Scope.</b> <!-- SCOPE --> Each frame was fitted on {fit} common C-lobe Cα atoms from residues 226–255 and 301–344. Reference 1OL5 includes TPX2 and phosphothreonines 287 and 288. Crystal resemblance alone cannot establish catalytic activity. Across {len(frames)*4} local Chaperone RMSDBlock and NumPy comparisons, the largest difference was {error:.6f} Å (rounded).</p>
<footer><a href="aurora-measurements.csv" download>Frame measurements</a><a href="aurora-rmsf.csv" download>Per-residue fluctuations</a><a href="aurora-native.csv" download>Native validation</a><a href="https://osf.io/afg8h/">Cyphers et al. · MD archive</a><a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a><a href="https://github.com/choderalab/AurA-materials">Authors’ methods</a><a href="https://www.rcsb.org/structure/1OL5">Crystal reference</a></footer></body></html>"""
    # The short interpretation is specific to this published subset.
    narrative = json.loads((ROOT/"aurora-report-text.json").read_text(encoding="utf-8-sig"))
    for key in ("FINDING","SEGMENTS","SCOPE"):
        stem=stem.replace(f"<!-- {key} -->",narrative[key])
    (DIST/"aurora-report.html").write_text(stem,encoding="utf-8")

if __name__=="__main__":
    main()
