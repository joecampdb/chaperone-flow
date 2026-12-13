"""Compute periodic heavy-atom contact distances in the ten KRAS WT replicas."""
import csv,json,re,shlex,sys,struct
from pathlib import Path
import numpy as np
from kras_forecast_source import frame_key
from ligand_pair_fetch import ROOT
sys.path.insert(0,str(ROOT.parent/'kras/deps'))
from mdtraj.formats import DTRTrajectoryFile
DIST=ROOT.parent.parent/'dist'
ASSET=DIST/'kras-pair'
ASSET.mkdir(exist_ok=True)
PANEL=[12,61,62,63,64,68,69,72,95,96,99]
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HIE HID HIP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
def atoms(folder):
    section=next(folder.glob('*.cms')).read_text().split('f_m_ct {')[2]
    def table(name):
        part=re.search(name+r'\[\d+\] \{(.*?)\n\s*\}',section,re.S)[1]
        header,body,_=part.split(':::')
        keys=['id']+[s.strip() for s in header.splitlines() if s.strip() and not s.strip().startswith('#')]
        return [dict(zip(keys,shlex.split(s),strict=True)) for s in body.strip().splitlines()]
    rows=table('m_atom')
    sites=table('ffio_sites')
    assert all(x['s_ffio_type']=='atom' for x in sites[:len(rows)])
    unknown={x['s_m_pdb_residue_name'].strip() for x in rows}-AA-set('GDP ACE NMA MG HOH'.split())
    assert len(unknown)==1,unknown
    lig=unknown.pop()
    keep=[]; labels=[]
    for r in rows:
        res=r['s_m_pdb_residue_name'].strip()
        z=int(r['i_m_atomic_number'])
        if z<=1 or (res not in AA and res!=lig):continue
        keep.append(int(r['id'])-1)
        labels.append((res,int(r['i_m_residue_number']),r['s_m_pdb_atom_name'].strip() or r['s_m_atom_name'].strip(),{6:'C',7:'N',8:'O',9:'F',15:'P',16:'S',17:'Cl'}[z]))
    return keep,labels,lig
def main():
    results=[]
    for d in sorted(ROOT.iterdir()):
        drug,rep=d.name.split('_')[0],int(d.name[-1])
        idx=(d/'timekeys').read_bytes();stride=struct.unpack('>I',idx[4:8])[0]
        keep,labels,lig=atoms(d)
        li=np.array([i for i,r in enumerate(labels) if r[0]==lig]);assert len(li)>30
        aa={n:np.array([i for i,r in enumerate(labels) if r[0]!=lig and r[1]==n]) for n in PANEL}
        assert labels[aa[12][0]][0]=='GLY'
        with DTRTrajectoryFile(str(d)) as t:
            for fid in range(0,len(t),stride):
                ps=frame_key(idx,fid)[0]; ns=ps/1000
                if not 200<=ns<=4900:continue
                t.seek(fid);xyz,time,box,ang=t.read(n_frames=1,atom_indices=keep)
                assert abs(time[0]-ps)<1.1 and np.allclose(ang,90,atol=.1)
                x=xyz[0];box=box[0]
                # Reimage each atom about the pocket, preserving the deposited coordinates modulo box translations.
                y=x.copy()
                previous=None
                for ri in dict.fromkeys(r[1] for r in labels if r[0]!=lig):
                    ids=[i for i,r in enumerate(labels) if r[0]!=lig and r[1]==ri]
                    ca=next(i for i in ids if labels[i][2]=='CA')
                    anchor=x[ca] if previous is None else previous
                    y[ids]=x[ids]-box*np.round((x[ids]-anchor)/box)
                    previous=y[ca]
                anchor=y[aa[95][0]]
                ligand=x[li]-box*np.round((x[li]-x[li[0]])/box)
                y[li]=ligand-box*np.round((ligand.mean(0)-anchor)/box)
                key=f'{drug}-{rep}-{fid}'
                out=[]
                for i,(res,ri,atom,el) in enumerate(labels):
                    rec='HETATM' if res==lig else 'ATOM  ';ch='L' if res==lig else 'A'
                    a,b,c=y[i]
                    out.append(f'{rec}{i+1:5} {atom[:4]:4} {res:>3} {ch}{ri:4}    {a:8.3f}{b:8.3f}{c:8.3f}{1.:6.2f}{0.:6.2f}          {el:>2}')
                (ASSET/(key+'.pdb')).write_text('\n'.join(out)+'\nEND\n')
                for n,ids in aa.items():
                    delta=x[ids,None]-x[li]
                    delta-=box*np.round(delta/box)
                    dist=np.linalg.norm(delta,axis=2)
                    a,b=np.unravel_index(np.argmin(dist),dist.shape)
                    results.append(dict(drug=drug,rep=rep,frame=fid,ns=round(ns,6),res=labels[ids[a]][0].replace('HIE','HIS')+str(n),distance=round(float(dist[a,b]),5),proteinAtom=labels[ids[a]][2],ligandAtom=labels[li[b]][2],key=key))
    with (ASSET/'measurements.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
if __name__=='__main__':main()
