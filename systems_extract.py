"""Extract displayed atoms from the accompanying public PDB entries."""
import json
import math
from pathlib import Path
here=Path(__file__).resolve().parent/'dist'
scenes={}
for code in ['1OL5','4LYF','1I7K','UB-UBE2C-RNF214']:
    src=(here/f'systems-{code}.pdb').read_text().splitlines()
    lines=[s for s in src if s.startswith(('ATOM  ','HETATM')) and s[16] in ' A']
    points=[]
    bonds=[]
    serials={}
    previous={}
    anchors={}
    for s in lines:
        chain=s[21]
        atom=s[12:16].strip()
        num=int(s[22:26])
        res=s[17:20].strip()
        tag=None
        if code=='1OL5' and chain in 'AB' and atom=='CA':
            tag='TPX2' if chain=='B' else 'Aurora A'
        elif code=='4LYF' and chain=='B':
            if atom=='CA' and s.startswith('ATOM'): tag='Switch II' if 60<=num<=76 else 'KRAS'
            if res=='21C' and s[76:78].strip()!='H': tag='Compound 8'
            if atom=='SG' and num==12: tag='Cys12 Sγ'
        elif code=='1I7K' and chain=='A' and atom=='CA':
            tag='UBE2C'
        elif code=='UB-UBE2C-RNF214' and chain in 'ABC':
            if atom=='CA' or (chain,num,atom)==('A',76,'C'):
                tag={'A':'Ubiquitin','B':'UBE2C','C':'RNF214 fragment'}[chain]
        if not tag: continue
        i=len(points)
        points.append([float(s[30:38]),float(s[38:46]),float(s[46:54]),tag])
        anchors[chain,num,atom]=i
        serials[int(s[6:11])]=i
        if atom=='CA':
            if chain in previous and previous[chain][1]+1==num:
                bonds.append([previous[chain][0],i])
            previous[chain]=(i,num)
    if code=='4LYF':
        keys={tuple(sorted(b)) for b in bonds}
        for s in src:
            if s.startswith('CONECT'):
                links=[int(s[j:j+5]) for j in range(6,len(s),5) if s[j:j+5].strip()]
                for end in links[1:]:
                    if links[0] in serials and end in serials and end!=links[0]:
                        keys.add(tuple(sorted([serials[links[0]],serials[end]])))
        bonds=sorted(keys)
    assert len(points)>100
    scenes[code]=dict(points=points,bonds=bonds)
    if code=='UB-UBE2C-RNF214':
        contacts=[]
        for a,b,expected in [
            (('A',44,'CA'),('B',137,'CA'),7.624808311462402),
            (('A',76,'C'),('B',114,'CA'),4.392948627471924),
        ]:
            i,j=anchors[a],anchors[b]
            distance=math.dist(points[i][:3],points[j][:3])
            assert abs(distance-expected)<.00001
            contacts.append(dict(atoms=[i,j],distance=distance))
        scenes[code]['contacts']=contacts
(here/'systems-data.js').write_text('window.systemScenes = '+json.dumps(scenes,separators=(',',':'))+';\n')
