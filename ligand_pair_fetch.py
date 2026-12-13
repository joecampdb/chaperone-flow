"""Acquire the first indexed DTR record of each trajectory block at its original frame ID."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import struct, zlib, zipfile, requests
import kras_source as src
from kras_forecast_source import frame_key

ROOT=Path(__file__).resolve().parent/'raw'/'ligand-comparison'
def run(item):
    name,size=item
    src.URL='https://zenodo.org/records/10812233/files/'+name
    src.SIZE=size
    out=ROOT/Path(name).stem
    out.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(src.RemoteZip()) as z:
        meta=[n for n in z.namelist() if '__MACOSX' not in n and n.endswith(('out.cms','/timekeys','/metadata','/clickme.dtr'))]
        for n in meta:
            p=out/Path(n).name
            if not p.exists():p.write_bytes(z.read(n))
        key=next(n for n in meta if n.endswith('/timekeys'))
        idx=(out/'timekeys').read_bytes()
        stride=struct.unpack('>I',idx[4:8])[0]
        files=sorted((f for f in z.infolist() if f.filename.startswith(key.rsplit('/',1)[0]+'/frame')),key=lambda f:f.filename)
    def get(pair):
        i,f=pair
        _,offset,length=frame_key(idx,i*stride)
        p=out/Path(f.filename).name
        if p.exists() and p.stat().st_size==length:return
        assert offset==0
        remote=src.RemoteZip();remote.seek(f.header_offset)
        buf=remote.read(length+65536)
        assert buf[:4]==b'PK\x03\x04'
        n,e=struct.unpack('<HH',buf[26:30])
        assert buf[30:30+n].decode()==f.filename
        payload=buf[30+n+e:]
        data=zlib.decompressobj(-15).decompress(payload) if f.compress_type==8 else payload
        assert data[:4]==b'DESM' and len(data)>=length and struct.unpack('>I',data[8:12])[0]==length
        p.write_bytes(data[:length]);remote.session.close()
    with ThreadPoolExecutor(3) as pool:list(pool.map(get,enumerate(files)))
    print(name,len(files),stride,flush=True)
if __name__=='__main__':
    j=requests.get('https://zenodo.org/api/records/10812233',timeout=30).json()
    with ProcessPoolExecutor(3) as pool:list(pool.map(run,[(f['key'],f['size']) for f in j['files'] if 'KRAS_WT' in f['key']]))
