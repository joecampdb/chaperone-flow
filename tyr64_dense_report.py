"""Publish a printable sensitivity analysis, retaining the original screen as an appendix."""
from pathlib import Path
import pandas as pd
import numpy as np
from ligand_pair_analysis import ASSET,DIST
from tyr64_dense_analysis import CUTS,OUT
def main():
    stat=pd.read_csv(OUT/'occupancies.csv')
    frames=pd.read_csv(OUT/'frames.csv')
    base=DIST/'kras-contact-report.html'
    archive=DIST/'kras-contact-screen.html'
    if not archive.exists():
        assert 'Tyr64 distinguishes' in base.read_text(encoding='utf8')
        archive.write_bytes(base.read_bytes())
    page=archive.read_text(encoding='utf8').split('<h1>')[0]
    page=page.replace('two inhibitors, ten replicas','Tyr64 sensitivity analysis')
    a,s='Adagrasib','Sotorasib'
    table=[];reps=[];sens=[]
    for c in CUTS:
        g=stat[stat.cutoff==c]
        x,y=(g[g.drug==d].percent.to_numpy() for d in (a,s))
        diff=x.mean()-y.mean();sens.append(diff)
        # Remove one entire run from each group in every possible combination.
        loo=[np.delete(x,i).mean()-np.delete(y,j).mean() for i in range(5) for j in range(5)]
        def linked_mean(drug,mean):
            match=frames[(frames.drug==drug)&(frames.example==f'hit-{c}')]
            if match.empty:return f'{mean:.1f}%'
            key=match.iloc[0].key
            return f'<a href="kras-pair/frame.html?sample=dense&amp;res=TYR64&amp;frame={key}&amp;cut={c}" title="Contact example from replica 1">{mean:.1f}%</a>'
        table.append(f'<tr><th>{c:.1f} Å</th><td>{linked_mean(a,x.mean())}</td><td>{linked_mean(s,y.mean())}</td><td>{diff:+.1f}</td><td>{min(loo):+.1f} to {max(loo):+.1f}</td><td>{"Yes" if x.min()>y.max() else "No"}</td></tr>')
        if c==4:
            for d,v in ((a,x),(s,y)):
                cells=[]
                for r in frames[(frames.drug==d)&(frames.example=='median')].sort_values('rep').itertuples():
                    val=v[r.rep-1]
                    cells.append(f'<td><a style="--v:{val:.1f}%" href="kras-pair/frame.html?frame={r.key}&amp;res=TYR64&amp;sample=dense" title="Frame {r.frame}, {r.distance:.2f} Å">{val:.1f}%</a></td>')
                reps.append('<tr><th>'+d+'</th>'+''.join(cells)+'</tr>')
            main_gap=diff
            sep=(f'The least frequent adagrasib run ({x.min():.1f}%) exceeded the most frequent sotorasib run ({y.max():.1f}%).' if x.min()>y.max() else f'The replica ranges overlap: {x.min():.1f}–{x.max():.1f}% for adagrasib and {y.min():.1f}–{y.max():.1f}% for sotorasib.')
            def difference(col):return g[g.drug==a][col].mean()-g[g.drug==s][col].mean()
            early,late,side=map(difference,['early','late','sidechain'])
    # Recreate coarse 20-frame screens at 47 offsets of the same physical grid.
    dense=pd.read_csv(OUT/'distances.csv').sort_values(['drug','rep','ns'])
    dense['tick']=dense.groupby(['drug','rep']).cumcount()
    coarse=dense[dense.tick<940].assign(hit=lambda g:g.distance<=4,phase=lambda g:g.tick%47)
    phase=coarse.groupby(['phase','drug','rep']).hit.mean().unstack(['drug','rep'])*100
    phase_gaps=phase[a].mean(axis=1)-phase[s].mean(axis=1)
    separates=int((phase[a].min(axis=1)>phase[s].max(axis=1)).sum())
    headline='Tyr64 favors adagrasib across contact cutoffs.' if min(sens)>0 else 'The Tyr64 result depends on the contact cutoff.'
    page+=f"""<h1>{headline}</h1><p>In GDP-bound wild-type KRAS, the original 200-frame screen gave adagrasib a 44-point mean occupancy advantage at 4.0 Å. Resampling the same trajectories every 5 ns gives <b>{main_gap:+.1f} points</b>. {sep}</p>
<h2>Does the result depend on the definition of contact?</h2><div class="scroll"><table><thead><tr><th>Cutoff</th><th>Adagrasib<br>mean</th><th>Sotorasib<br>mean</th><th>Gap<br>(points)</th><th>Gap after omitting one<br>replica per drug</th><th>All five adagrasib runs<br>above all five sotorasib?</th></tr></thead><tbody>{''.join(table)}</tbody></table></div>
<p><small>Linked means open a contact example from replica 1 at that cutoff. The omission range covers all 25 ways of removing one run from each group. It measures sensitivity to individual runs and carries no confidence level.</small></p>
<h2>Inspect the replicas at 4.0 Å</h2><div class="scroll"><table><thead><tr><th>Inhibitor</th><th>R1</th><th>R2</th><th>R3</th><th>R4</th><th>R5</th></tr></thead><tbody>{''.join(reps)}</tbody></table></div><p>Each percentage opens the MD frame nearest that replica’s median Tyr64–ligand distance, with the closest atoms identified. R1–R5 are independent run labels within each drug.</p>
<p class="note"><b>Two further checks at 4.0 Å.</b> The mean gap was {early:+.1f} points in the first half of the window and {late:+.1f} in the second. Restricting Tyr64 to side-chain heavy atoms gave {side:+.1f} points. The whole-residue measurement also counts backbone contacts.</p>
<p><b>What sparse sampling can change.</b> Taking just 20 frames per run, 235 ns apart, at 47 alternative starting offsets gave mean gaps of {phase_gaps.min():+.0f} to {phase_gaps.max():+.0f} points. {separates} of 47 offsets separated every replica at 4.0 Å. These offsets reuse the same simulations.</p>
<h2>Scope of the claim</h2><p>Five deposited 5-µs trajectories per ligand; 941 snapshots per run at nominal 5-ns intervals from 0.20 to 4.90 µs inclusive. Each snapshot contributes the shortest periodic distance between ligand and Tyr64 heavy atoms. All sampled frames enter the denominator, and the five runs have equal weight. Denser sampling improves the occupancy estimate within these same ten runs. Independent simulations or experiments would be needed to establish generality, binding affinity, or applicability to G12C.</p>
<footer>Source MD: Tatu Pantsar and Kari Kopra. <a href="https://doi.org/10.5281/zenodo.10812233">Trajectories &amp; license</a><a href="https://doi.org/10.1021/acschembio.4c00315">Study</a><a href="kras-pair/dense/occupancies.csv" download>Replica counts by cutoff</a><a href="kras-pair/dense/distances.csv" download>9,410 distances</a><a href="kras-contact-screen.html">Original 11-residue screen</a></footer></body></html>"""
    base.write_text(page,encoding='utf8')
if __name__=='__main__':main()
