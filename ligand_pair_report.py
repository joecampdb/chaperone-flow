"""Build the client report and its downloadable per-replica occupancy table."""
from pathlib import Path
import pandas as pd
from ligand_pair_analysis import DIST, ASSET
data=pd.read_csv(ASSET/'measurements.csv')
drugs=['Adagrasib','Sotorasib']
data['hit']=data.distance<=4
rates=data.groupby(['res','drug','rep']).agg(frames=('hit','size'),hits=('hit','sum'),occupancy=('hit','mean')).reset_index()
assert len(rates)==110 and (rates.frames==20).all()
rates.to_csv(ASSET/'replica-occupancies.csv',index=False)
matrix=rates.pivot(index='res',columns=['drug','rep'],values='occupancy')*100
rows=[]
for res in ['TYR64','GLU62','ARG68','GLU63','TYR96','HIS95','GLN99','MET72','ASP69','GLN61','GLY12']:
    cells=[]
    for drug in drugs:
        for rep in range(1,6):
            g=data[(data.res==res)&(data.drug==drug)&(data.rep==rep)]
            f=g.loc[(g.distance-g.distance.median()).abs().idxmin()]
            url=f'kras-pair/frame.html?frame={f.key}&amp;res={res}'
            v=matrix.loc[res,(drug,rep)]
            cells.append(f'<td><a style="--v:{v}%" href="{url}" title="{drug}, replica {rep}, frame {f.frame}, {f.distance:.2f} Å">{v:.0f}</a></td>')
    diff=matrix.loc[res,'Adagrasib'].mean()-matrix.loc[res,'Sotorasib'].mean()
    rows.append(f'<tr><th scope="row">{res.title()}</th>'+''.join(cells)+f'<td><b>{diff:+.0f}</b></td></tr>')
page="""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>KRAS WT · two inhibitors, ten replicas</title><style>
*{box-sizing:border-box}body{max-width:910px;margin:20px auto;padding:0 20px;color:#192845;background:#fffcf4;font:15px/1.42 system-ui}header,footer{border-top:2px solid #253f96;padding:.5em 0}header{display:flex;justify-content:space-between;gap:1em}h1{font:italic 2.7rem/1.03 Georgia;margin:.45em 0 .25em;color:#253f96}h2{font:600 1.15rem Georgia;margin:.7em 0 .2em}p{margin:.35em 0 .6em}a{color:#253f96}table{border-collapse:collapse;width:100%;font:14px/1.3 system-ui;font-variant-numeric:tabular-nums}th,td{padding:3px;text-align:center;border-bottom:1px solid #d2d1c6}tbody th{text-align:left}td a{display:block;color:#173646;background:linear-gradient(to right,#cfe6de var(--v),transparent var(--v));text-decoration:underline;text-underline-offset:2px}td:nth-child(7){border-left:2px solid #b9b9b3}.scroll{overflow-x:auto}small,footer{font-size:.83rem}.note{background:#eceee8;padding:.55em .8em}button{cursor:pointer}footer a{margin-right:10px}@page{size:letter;margin:12mm}@media print{body{padding:0;margin:0;font-size:10pt;background:white}button{display:none}h1{font-size:25pt}table{font-size:9pt}td,th{padding:2px}.scroll{overflow:visible}footer,small{font-size:8pt}}@media(max-width:500px){body{padding:0 12px}h1{font-size:2.1rem}table{min-width:530px}}
</style></head><body><header><a href="index.html">Chaperone Flow</a><span>KRAS WT · pocket contact analysis</span><button onclick="print()">Print</button></header>
<h1>Tyr64 distinguishes the two inhibitors most consistently.</h1>
<p>In GDP-bound wild-type KRAS, Tyr64 contacted adagrasib in <strong>35–75%</strong> of sampled frames in each replica, versus <strong>0–30%</strong> for sotorasib. The means were 57% and 13%. The ranges clear one another by only one sampled frame. Tyr64 is the first contact to recheck at higher time resolution.</p>
<h2>Contact occupancy by simulation replica (%)</h2><p>Click a percentage to rotate its actual MD frame nearest the replica’s median distance. Δ is the difference between the five-replica means, adagrasib minus sotorasib, in percentage points.</p>
<div class="scroll"><table><thead><tr><th rowspan="2">Residue</th><th colspan="5">Adagrasib</th><th colspan="5">Sotorasib</th><th rowspan="2">Δ</th></tr><tr>"""+'<th>R1</th><th>R2</th><th>R3</th><th>R4</th><th>R5</th>'*2+'</tr></thead><tbody>'+''.join(rows)+"""</tbody></table></div>
<p class="note"><b>Glu62 has the largest mean gap</b> (76% vs 21%), but adagrasib replica 3 falls to 15%. The mean difference persists at 3.5 Å (+43 points) and 4.5 Å (+47). Arg68 favors sotorasib on average; Tyr96 touches both ligands in every sampled frame.</p>
<h2>How to read the evidence</h2><p>Five separate 5-µs trajectories per ligand. We sampled one frame per Desmond trajectory block within 0.2–4.9 µs, giving 20 frames per run (200 total), roughly 235–244 ns apart. A contact means any ligand and residue heavy atoms within 4.0 Å using periodic distances. Every sampled frame enters the denominator. Replica numbers are labels within each ligand. This coarse, 11-residue screen estimates proximity; contact lifetimes, affinity and G12C selectivity require different evidence.</p>
<footer>MD data by Tatu Pantsar and Kari Kopra. Analysis and frame selection by Chaperone Flow. <a href="https://doi.org/10.5281/zenodo.10812233">Source trajectories &amp; license</a><a href="https://doi.org/10.1021/acschembio.4c00315">Study</a><a href="kras-pair/replica-occupancies.csv" download>Replica counts</a><a href="kras-pair/measurements.csv" download>All 2,200 distances</a></footer></body></html>"""
(DIST/'kras-contact-report.html').write_text(page,encoding='utf8')
