"""Sample the first physical frame of each DTR block in Pantsar's published replica 1.

Uses HTTP ranges and the ZIP directory to avoid downloading water coordinates for
all 10,010 frames. MDTraj reads the original DTR index, metadata and complete
sampled records. The full-member ZIP CRC is checked for the CMS and index.
"""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import re
import shlex
import struct
import sys
import zipfile
import zlib

import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

URL = "https://zenodo.org/records/3711537/files/Full_replica1.zip"
ROOT = Path(__file__).resolve().parent / "raw" / "kras"
SIZE = 3717837395
DTR_NAME = "Full_replica1_10us_trj"
CMS = "Full_replica1_10us-out.cms"

class RemoteZip(io.RawIOBase):
    def __init__(self):
        self.pos = 0
        self.session = requests.Session()
        self.session.mount("https://", HTTPAdapter(max_retries=Retry(
            total=4, backoff_factor=1, status_forcelist=(429,500,502,503,504))))
    def seek(self, offset, whence=0):
        self.pos = offset if whence == 0 else self.pos + offset if whence == 1 else SIZE + offset
        return self.pos
    def tell(self):
        return self.pos
    def seekable(self):
        return True
    def read(self, size=-1):
        hi = SIZE - 1 if size < 0 else min(SIZE - 1,self.pos + size - 1)
        if self.pos > hi:
            return b""
        interval = f"{self.pos}-{hi}"
        r = self.session.get(URL+"?range="+interval,headers={"Range":"bytes="+interval},timeout=60)
        r.raise_for_status()
        assert r.status_code == 206 and r.headers["Content-Range"] == f"bytes {interval}/{SIZE}"
        self.pos = hi + 1
        return r.content

def download():
    ROOT.mkdir(parents=True,exist_ok=True)
    remote=RemoteZip()
    z=zipfile.ZipFile(remote)
    for name in [CMS,*[f"{DTR_NAME}/{s}" for s in ("metadata","timekeys","clickme.dtr")]]:
        target=ROOT/name
        target.parent.mkdir(parents=True,exist_ok=True)
        if not target.exists() or zlib.crc32(target.read_bytes())!=z.getinfo(name).CRC:
            target.write_bytes(z.read(name))
    files=sorted((i for i in z.infolist() if i.filename.startswith(DTR_NAME+"/frame")),key=lambda i:i.filename)
    def prefix(member):
        target=ROOT/member.filename
        # Each archive member is a contiguous DEFLATE stream. Only the complete
        # first DTR record is needed. Its length is identified in the DTR header.
        if target.is_file() and target.stat().st_size == 405504:
            return
        f=RemoteZip()
        f.seek(member.header_offset)
        buf=f.read(520000)
        assert buf[:4]==b"PK\x03\x04" and member.compress_type==zipfile.ZIP_DEFLATED
        name,extra=struct.unpack("<HH",buf[26:30])
        assert buf[30:30+name].decode()==member.filename
        record=zlib.decompressobj(-15).decompress(buf[30+name+extra:])
        assert record[:4]==b"DESM" and struct.unpack(">I",record[8:12])[0]==405504
        assert len(record)>=405504
        target.write_bytes(record[:405504])
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(prefix,files))

def select_atoms():
    s=(ROOT/CMS).read_text()
    def table(name,n):
        body=re.search(r"\b"+name+r"\["+str(n)+r"\] \{(.*?)\n\s*\}",s,re.S)[1]
        cols,rows,_=body.split(":::")
        cols=["index"]+[c.strip() for c in cols.strip().splitlines() if not c.strip().startswith("#")]
        return cols,rows.strip().splitlines()
    # All non-solvent solute atoms precede two virtual particles in this CMS.
    cols,records=table("m_atom",33572)
    _,sites=table("ffio_sites",2755)
    assert all(" atom " in r for r in sites[:2753]) and all(" pseudo " in r for r in sites[2753:])
    kept=[]
    atoms=[]
    elements={6:"C",7:"N",8:"O",9:"F",15:"P",16:"S",17:"Cl"}
    ligand_count=0
    for line in records[:2753]:
        r=dict(zip(cols,shlex.split(line),strict=True))
        resname=r["s_m_pdb_residue_name"].strip(); resid=int(r["i_m_residue_number"])
        anum=int(r["i_m_atomic_number"])
        if anum==1 or (resid>200 and resname!="O5Y"):continue
        kept.append(int(r["index"])-1)
        source_name=r["s_m_atom_name"].strip()
        pdb_name=r["s_m_pdb_atom_name"].strip()
        if resname=="O5Y":
            ligand_count+=1
        # Maestro names can be duplicated or longer than four characters. Keep
        # original names and atom indices; assign display labels only if blank.
        name=pdb_name or f"{elements[anum]}X{ligand_count}"
        atoms.append(dict(name=name,resid=resid,resname=resname,
                         chain=r["s_m_chain_name"],element=elements[anum],cms_atom_id=int(r["index"]),
                         cms_name=source_name,cms_pdb_name=pdb_name))
    remap={gid:i for i,gid in enumerate(kept)}
    ligand=[i for i,a in enumerate(atoms) if a["resname"]=="O5Y"]
    _,rows=table("m_bond",23289); bonds=[]
    for row in rows:
        _,a,b,*_=row.split()
        i,j=int(a)-1,int(b)-1
        if i in remap and j in remap:bonds.append([remap[i],remap[j]])
    bonds=sorted({tuple(sorted(pair)) for pair in bonds})
    links=[(i,j) if j in ligand else (j,i) for i,j in bonds if (i in ligand)!=(j in ligand)]
    assert len({atoms[i]["name"] for i in ligand})==len(ligand)
    assert len(links)==1
    sg,c=links[0]
    assert atoms[sg]["name"]=="SG" and atoms[sg]["resid"]==12 and atoms[c]["element"]=="C"
    return kept,dict(atoms=atoms,bonds=bonds,ligand_indices=ligand,tether=[sg,c],replica=1,
                     source="https://doi.org/10.5281/zenodo.3711537",archive=URL,
                     ligand="AMG 510 (sotorasib)",cms_sha256=hashlib.sha256((ROOT/CMS).read_bytes()).hexdigest())

def decode():
    sys.path.insert(0,str(ROOT/"deps"))
    from mdtraj.formats import DTRTrajectoryFile
    kept,top=select_atoms()
    folder=ROOT/DTR_NAME
    index=(folder/"timekeys").read_bytes()
    magic,per_block,key_size=struct.unpack(">4sII",index[:12])
    assert (magic,per_block,key_size)==(b"DESK",260,24)
    frames=np.arange(0,(len(index)-12)//key_size,per_block)
    xyz=[]; times=[]
    with DTRTrajectoryFile(str(folder)) as traj:
        assert len(traj)==10010
        for frame in frames:
            traj.seek(int(frame)); coord,t,_,_=traj.read(n_frames=1,atom_indices=kept)
            xyz.append(coord[0]);times.append(t[0])
    xyz=np.array(xyz); times=np.array(times)
    bondlen=np.linalg.norm(xyz[:,top["tether"][0]]-xyz[:,top["tether"][1]],axis=1)
    print("Frame IDs, times ps:",list(zip(frames,times))[::8],frames[-1],times[-1])
    print("Tether endpoints, range:", [top["atoms"][a] for a in top["tether"]],bondlen.min(),bondlen.max())
    # Check every displayed covalent bond, independently of absolute translations.
    # Fail on PBC tears, wrong atom ordering or length-unit mistakes.
    a,b=np.array(top["bonds"]).T
    lengths=np.linalg.norm(xyz[:,a]-xyz[:,b],axis=2)
    assert np.all((lengths>0.95)&(lengths<2.35)),(lengths.min(),lengths.max())
    assert np.all((bondlen>1.65)&(bondlen<2.02))
    assert np.isclose(times[0],0,atol=.01) and np.all((np.diff(times)>258000)&(np.diff(times)<261000))
    (ROOT/"topology.json").write_text(json.dumps(top,separators=(",",":")))
    np.savez_compressed(ROOT/"samples.npz",xyz=xyz,times_ps=times,frame_ids=frames)
    checks={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.glob("frame*"))}
    (ROOT/"dtr-sample-hashes.json").write_text(json.dumps(checks,indent=2))
if __name__=="__main__":
    download()
    decode()
