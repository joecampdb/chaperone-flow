"""Audit Tyr64 proximity on a common time grid and export the ten median-distance frames."""
import numpy as np
import pandas as pd
from tyr64_dense_fetch import CACHE,GRID,ROOT
from ligand_pair_analysis import atoms,ASSET
OUT=ASSET/'dense'
CUTS=[3.,3.5,4.,4.5,5.]
def export_pose(labels,lig,x,box,path):
    mask=np.array([a[0]==lig for a in labels])
    y=x.copy()
    prev=None
    for ri in dict.fromkeys(r[1] for r in labels if r[0]!=lig):
        ids=[i for i,r in enumerate(labels) if r[1]==ri and r[0]!=lig]
        ca=next(i for i in ids if labels[i][2]=='CA')
        center=x[ca] if prev is None else prev
        y[ids]=x[ids]-box*np.round((x[ids]-center)/box)
        prev=y[ca]
    l=x[mask];l=l-box*np.round((l-l[0])/box)
    anchor=y[next(i for i,r in enumerate(labels) if r[:3]==('TYR',64,'CA'))]
    y[mask]=l-box*np.round((l.mean(0)-anchor)/box)
    records=[]
    for i,((res,ri,atom,el),(a,b,c)) in enumerate(zip(labels,y)):
        rec,ch=('HETATM','L') if mask[i] else ('ATOM  ','A')
        records.append(f'{rec}{i+1:5} {atom[:4]:4} {res:>3} {ch}{ri:4}    {a:8.3f}{b:8.3f}{c:8.3f}{1.:6.2f}{0.:6.2f}          {el:>2}')
    path.write_text('\n'.join(records)+'\nEND\n')
def analyze():
    OUT.mkdir(exist_ok=True)
    rows=[];links=[]
    for d in sorted(ROOT.iterdir()):
        drug,rep=d.name.split('_')[0],int(d.name[-1])
        _,labels,lig=atoms(d)
        ids=np.array([i for i,r in enumerate(labels) if r[:2]==('TYR',64)])
        li=np.array([i for i,r in enumerate(labels) if r[0]==lig])
        lookup={};local=[]
        for path in sorted((CACHE/d.name).glob('frame*.npz')):
            with np.load(path) as z:
                for k,(fid,ns,x,box) in enumerate(zip(z['ids'],z['ns'],z['xyz'],z['box'])):
                    delta=x[ids,None,:].astype(float)-x[li];delta-=box*np.round(delta/box)
                    dist=np.linalg.norm(delta,axis=-1);a,b=np.unravel_index(dist.argmin(),dist.shape)
                    sc=[i for i,j in enumerate(ids) if labels[j][2] not in ('N','O','C','CA')]
                    key=f'{drug}-{rep}-{fid}'
                    local.append(dict(drug=drug,rep=rep,frame=fid,ns=ns,res='TYR64',distance=float(dist[a,b]),proteinAtom=labels[ids[a]][2],ligandAtom=labels[li[b]][2],key=key,sidechainDistance=dist[sc].min()))
                    lookup[fid]=(path,k)
        assert len(local)==len(GRID) and np.allclose([r['ns'] for r in local],GRID,rtol=0,atol=.02),d
        rows.extend(local)
        med=np.median([r['distance'] for r in local])
        picks=[('median',min(local,key=lambda r:abs(r['distance']-med)))]
        if rep==1:
            for cutoff in CUTS:
                hits=[r for r in local if r['distance']<=cutoff]
                if hits:
                    median_hit=np.median([r['distance'] for r in hits])
                    picks.append((f'hit-{cutoff}',min(hits,key=lambda r:abs(r['distance']-median_hit))))
        for example,r in picks:
            path,k=lookup[r['frame']]
            with np.load(path) as z:export_pose(labels,lig,z['xyz'][k],z['box'][k],OUT/(r['key']+'.pdb'))
            links.append(dict(r,example=example))
    x=pd.DataFrame(rows); x.to_csv(OUT/'distances.csv',index=False)
    pd.DataFrame(links).to_csv(OUT/'frames.csv',index=False)
    occ=[]
    for c in CUTS:
        for (drug,rep),g in x.groupby(['drug','rep']):
            hit=g.distance<=c
            occ.append(dict(cutoff=c,drug=drug,rep=rep,n=len(g),hits=int(hit.sum()),percent=100*hit.mean(),early=100*hit[g.ns<2550].mean(),late=100*hit[g.ns>=2550].mean(),sidechain=100*(g.sidechainDistance<=c).mean()))
    pd.DataFrame(occ).to_csv(OUT/'occupancies.csv',index=False)
if __name__=='__main__':analyze()
