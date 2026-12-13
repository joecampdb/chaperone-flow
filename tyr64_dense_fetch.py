"""Sample the nearest source frame to each 5 ns timestamp; CRC-check complete ZIP members."""
import shutil,struct,tempfile,zipfile,zlib,os,time
from functools import partial
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import requests,numpy as np
from ligand_pair_analysis import ROOT,atoms,DTRTrajectoryFile
from kras_forecast_source import frame_key
import kras_source as src
CACHE=ROOT.parent/'tyr64-dense'
GRID=np.arange(200.,4900.1,5.)
def block(job, member, selected, keep, keys, url, size):
    dest=CACHE/job.name/(Path(member.filename).name+'.npz')
    if dest.exists():return
    for attempt in range(4):
        try:
            with tempfile.TemporaryDirectory() as tmp:
                tmp=Path(tmp)
                # The short archive header and compressed bytes are fetched in one range.
                lo=member.header_offset; hi=min(size-1,lo+member.compress_size+2047)
                interval=f'{lo}-{hi}'
                with requests.get(url+'?range='+interval,headers={'Range':'bytes='+interval},stream=True,timeout=(30,90)) as r:
                    r.raise_for_status()
                    assert r.headers['Content-Range']==f'bytes {interval}/{size}'
                    it=r.iter_content(1024*1024);first=next(it);n,e=struct.unpack('<HH',first[26:30])
                    assert first[:4]==b'PK\x03\x04' and first[30:30+n].decode()==member.filename and member.compress_type==8
                    dec=zlib.decompressobj(-15);left=member.compress_size;crc=0
                    from itertools import chain
                    with (tmp/'frame000000000').open('wb') as f:
                        for part in chain([first[30+n+e:]],it):
                            buf=part[:left];left-=len(buf);raw=dec.decompress(buf);f.write(raw);crc=zlib.crc32(raw,crc)
                            if not left:break
                    assert dec.eof and crc==member.CRC and (tmp/'frame000000000').stat().st_size==member.file_size
                for name in ['metadata','clickme.dtr']:shutil.copy(job/name,tmp/name)
                rows=b''.join(keys[12+24*i:36+24*i] for i in selected)
                (tmp/'timekeys').write_bytes(struct.pack('>4sII',b'DESK',len(selected),24)+rows)
                with DTRTrajectoryFile(str(tmp)) as t:xyz,ps,box,ang=t.read(atom_indices=keep)
                ns=np.array([frame_key(keys,i)[0]/1000 for i in selected])
                assert np.allclose(ps/1000,ns,atol=.001,rtol=0) and np.allclose(ang,90,atol=.1)
                temp=dest.with_suffix('.tmp.npz');np.savez(temp,ids=selected,ns=ns,xyz=xyz,box=box);os.replace(temp,dest)
            return
        except Exception:
            if attempt==3:raise
            time.sleep(2**attempt)
def main():
    files=requests.get('https://zenodo.org/api/records/10812233',timeout=30).json()['files']
    with ThreadPoolExecutor(10) as pool:
        jobs=[]
        for f in sorted(files,key=lambda f:f['key']):
            if 'KRAS_WT' not in f['key']:continue
            d=ROOT/Path(f['key']).stem;(CACHE/d.name).mkdir(parents=True,exist_ok=True)
            keep,_,_=atoms(d);keys=(d/'timekeys').read_bytes();stride=struct.unpack('>I',keys[4:8])[0]
            times=np.array([frame_key(keys,i)[0]/1000 for i in range((len(keys)-12)//24)])
            ids=np.array([np.argmin(abs(times-t)) for t in GRID]);assert len(set(ids))==len(GRID) and max(abs(times[ids]-GRID))<.02
            blocks=set(ids//stride)
            if all((CACHE/d.name/f'frame{i:09d}.npz').is_file() for i in blocks):continue
            src.URL=url='https://zenodo.org/records/10812233/files/'+f['key'];src.SIZE=size=f['size']
            with zipfile.ZipFile(src.RemoteZip()) as z:
                for m in z.infolist():
                    name=Path(m.filename).name
                    if not name.startswith('frame') or '__MACOSX' in m.filename:continue
                    selected=ids[ids//stride==int(name[5:])].tolist()
                    if selected:jobs.append(pool.submit(block,d,m,selected,keep,keys,url,size))
        for i,j in enumerate(as_completed(jobs),1):
            j.result()
            if i%20==0:print(i,'/',len(jobs),flush=True)
if __name__=='__main__':main()
