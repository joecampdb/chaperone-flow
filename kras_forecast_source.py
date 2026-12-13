"""Extract source-indexed, fixed-lag KRAS switch-II samples from three Pantsar replicas."""
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import struct
import sys
import zlib
import zipfile

import numpy as np

import kras_source as source
from export_frames import write_frame
from kras_analysis import EXCLUDE

PROJECT = Path(__file__).resolve().parent
OUT = PROJECT / "raw" / "kras-forecast"
DIST = PROJECT / "dist"
SIZES = (3717837395, 3718255475, 3718297060)
# Eleven time-separated triplets per replica support one-step and two-step evaluation.
BLOCKS = np.linspace(1, 37, 11, dtype=int)
OFFSETS = np.array([0, 12, 24])
LAG_PS = 12000.024


def frame_key(index, frame):
    words = struct.unpack_from(">6I", index, 12+24*frame)
    time = struct.unpack(">d", struct.pack(">II", words[1], words[0]))[0]
    return time, words[2]+(words[3]<<32), words[4]+(words[5]<<32)


def fetch_prefix(member, target, byte_count):
    if target.exists() and target.stat().st_size == byte_count:
        return
    stream = source.RemoteZip()
    stream.seek(member.header_offset)
    local = stream.read(30)
    if local[:4] != b"PK\x03\x04" or member.compress_type != zipfile.ZIP_DEFLATED:
        raise ValueError(member.filename)
    n, extra = struct.unpack("<HH", local[26:30])
    if stream.read(n).decode() != member.filename:
        raise ValueError("ZIP member mismatch")
    stream.seek(extra, 1)
    decoder = zlib.decompressobj(-15)
    gathered = bytearray()
    while len(gathered) < byte_count:
        block = stream.read(min(4_500_000,byte_count-len(gathered)+50_000))
        if not block:
            raise ValueError("Incomplete source ZIP data")
        gathered.extend(decoder.decompress(block))
    temp = target.with_suffix(".part")
    temp.write_bytes(gathered[:byte_count])
    temp.replace(target)


def process(replica):
    root = OUT / f"source{replica}"
    root.mkdir(parents=True, exist_ok=True)
    source.SIZE = SIZES[replica-1]
    source.URL = f"https://zenodo.org/records/3711537/files/Full_replica{replica}.zip"
    source.CMS = f"Full_replica{replica}_10us-out.cms"
    source.DTR_NAME = f"Full_replica{replica}_10us_trj"
    source.ROOT = root
    folder = root/source.DTR_NAME
    folder.mkdir(exist_ok=True)
    with zipfile.ZipFile(source.RemoteZip()) as archive:
        for name in [source.CMS,*[source.DTR_NAME+"/"+s for s in ("metadata","timekeys","clickme.dtr")]]:
            path = root/name
            if not path.exists() or zlib.crc32(path.read_bytes()) != archive.getinfo(name).CRC:
                path.write_bytes(archive.read(name))
        index = (folder/"timekeys").read_bytes()
        magic, stride, keylen = struct.unpack(">4sII",index[:12])
        assert (magic,stride,keylen)==(b"DESK",260,24)
        # Always validate the topology, frame counts and source times before the bulk download.
        kept, top = source.select_atoms()
        # The native DTR reader inspects frame zero to establish its atom layout.
        first = source.DTR_NAME + "/frame000000000"
        candidates = [(archive.getinfo(first),root/first,frame_key(index,0)[2])]
        for block in BLOCKS:
            frames = int(block)*stride+OFFSETS
            keys = [frame_key(index,int(x)) for x in frames]
            np.testing.assert_allclose(np.diff([k[0] for k in keys]),LAG_PS,atol=.001,rtol=0)
            filename = source.DTR_NAME + f"/frame{block:09d}"
            candidates.append((archive.getinfo(filename), root/filename, sum(keys[-1][1:])))
        print("Downloading exact triplets from", source.URL, flush=True)
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs=[pool.submit(fetch_prefix,*args) for args in candidates]
            for job in jobs:job.result()
    sys.path.insert(0,str(PROJECT/"raw"/"kras"/"deps"))
    from mdtraj.formats import DTRTrajectoryFile
    ref={}
    for line in (DIST/"systems-4LYF.pdb").read_text().splitlines():
        if line.startswith("ATOM") and line[21]=="B" and line[12:16].strip()=="CA" and line[16] in " A":
            ref[int(line[22:26])]=[float(line[i:i+8]) for i in (30,38,46)]
    atoms=top["atoms"]
    ca={a["resid"]:i for i,a in enumerate(atoms) if a["name"]=="CA" and a["chain"]==atoms[top["tether"][0]]["chain"] and a["resid"]<=166}
    target_res=list(range(60,77))
    target=[ca[r] for r in target_res]
    fit_res=sorted(r for r in ca.keys()&ref.keys() if 1<=r<=166 and not any(l<=r<=h for l,h in EXCLUDE))
    fit=[ca[r] for r in fit_res]
    ref_fit=np.array([ref[r] for r in fit_res])
    ligand=set(top["ligand_indices"])
    v_atoms=[dict(a,hetero=i in ligand) for i,a in enumerate(atoms)]
    dataset={"pdbAtoms":v_atoms,"source":source.URL,"bonds":top["bonds"]}
    pdb_dir=DIST/"frames"/f"kras-fcast-replica{replica}"
    pdb_dir.mkdir(exist_ok=True,parents=True)
    ids=(stride*BLOCKS[:,None]+OFFSETS).ravel()
    times=[]; posed=[]; bonds=[]; digests={}
    with DTRTrajectoryFile(str(folder)) as traj:
        for fid in ids:
            time,offset,size=frame_key(index,int(fid))
            with (folder/f"frame{fid//stride:09d}").open("rb") as f:
                f.seek(offset)
                record=f.read(size)
            assert record[:4]==b"DESM" and len(record)==size==struct.unpack(">I",record[8:12])[0]
            digests[str(int(fid))]=hashlib.sha256(record).hexdigest()
            traj.seek(int(fid))
            raw,t,_,_=traj.read(n_frames=1,atom_indices=kept)
            assert abs(float(t[0])-time) < 1.1
            xyz=raw[0].astype(float)
            center=xyz[fit].mean(axis=0); ref_center=ref_fit.mean(axis=0)
            u,_,vt=np.linalg.svd((xyz[fit]-center).T@(ref_fit-ref_center))
            rot=u@np.diag([1,1,np.sign(np.linalg.det(u@vt))])@vt
            posed.append((xyz[target]-center)@rot+ref_center); times.append(time)
            sg,c=top["tether"]
            bonds.append(np.linalg.norm(xyz[sg]-xyz[c]))
            i,j=np.asarray(top["bonds"]).T
            lengths=np.linalg.norm(xyz[i]-xyz[j],axis=1)
            assert np.all((lengths>.95)&(lengths<2.35))
            pdb=pdb_dir/f"{fid}.pdb"
            write_frame(pdb,dataset,{"id":fid,"xyz":xyz})
            back=np.array([[float(line[s:s+8]) for s in (30,38,46)] for line in pdb.read_text().splitlines() if line.startswith(("ATOM  ","HETATM"))])
            np.testing.assert_allclose(back,xyz,atol=.000501,rtol=0)
    assert min(bonds)>1.65 and max(bonds)<2.02
    pairs=np.array([[j*3+k,j*3+k+1] for j in range(len(BLOCKS)) for k in (0,1)])
    np.savez_compressed(OUT/f"replica{replica}.npz",xyz=np.array(posed),times_ps=times,frame_ids=ids,pair_indices=pairs)
    details=dict(replica=replica,archive=source.URL,cms_sha256=top["cms_sha256"],timekeys_sha256=hashlib.sha256(index).hexdigest(),
                 target_resids=target_res,fit_resids=fit_res,frame_ids=ids.tolist(),times_ps=times,tether_A=[min(bonds),max(bonds)],
                 source_record_sha256=digests)
    (root/"extraction.json").write_text(json.dumps(details,indent=2))
    return details, np.array([ref[r] for r in target_res])


def crystal_ca(path, chain):
    return {int(l[22:26]):np.array([float(l[i:i+8]) for i in (30,38,46)])
            for l in path.read_text().splitlines()
            if l.startswith("ATOM  ") and l[12:16].strip()=="CA" and l[21]==chain and l[16] in " A"}


def add_helix():
    """Retain an independently aligned α3 target using the downloadable PDB coordinates."""
    reference=crystal_ca(DIST/"systems-4LYF.pdb","B")
    helix=list(range(92,106))
    np.save(OUT/"helix_reference.npy",np.array([reference[r] for r in helix]))
    manifest_path=OUT/"manifest.json"
    info=json.loads(manifest_path.read_text())
    fit=info["fit_resids"]
    ref_fit=np.array([reference[r] for r in fit])
    for n in (1,2,3):
        source_path=OUT/f"replica{n}.npz"
        with np.load(source_path) as contents:
            arrays=dict(contents)
        poses=[]
        for i,fid in enumerate(arrays["frame_ids"]):
            ca=crystal_ca(DIST/"frames"/f"kras-fcast-replica{n}"/f"{fid}.pdb","A")
            xyz=np.array([ca[r] for r in fit])
            center=xyz.mean(axis=0); origin=ref_fit.mean(axis=0)
            u,_,vt=np.linalg.svd((xyz-center).T@(ref_fit-origin))
            rot=u@np.diag([1,1,np.sign(np.linalg.det(u@vt))])@vt
            np.testing.assert_allclose((np.array([ca[r] for r in range(60,77)])-center)@rot+origin,
                                       arrays["xyz"][i],atol=.0012,rtol=0)
            poses.append((np.array([ca[r] for r in helix])-center)@rot+origin)
        arrays["helix_xyz"]=np.array(poses)
        tmp=source_path.with_suffix(".tmp.npz")
        np.savez_compressed(tmp,**arrays)
        tmp.replace(source_path)
    info["helix_target"]="Cα residues 92–105 of the α3 pocket wall, same fit applied to source-derived PDBs at 0.001 Å precision"
    manifest_path.write_text(json.dumps(info,indent=2))


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(process,(1,2,3)))
    ref=results[0][1]
    for _,other in results: np.testing.assert_array_equal(ref,other)
    fits=[r[0]["fit_resids"] for r in results]
    assert fits[0]==fits[1]==fits[2]
    np.save(OUT/"reference.npy",ref)
    info=dict(source="https://doi.org/10.5281/zenodo.3711537",author="Tatu Pantsar",license="CC BY 4.0",
              reference="PDB 4LYF chain B; common external coordinate frame only, compound 8 in this reference",
              target="KRAS G12C Cα residues 60–76",condition="Cys12-tethered sotorasib, Full construct",
              lag_ps=LAG_PS,lag_tolerance_ps=.001,fit_resids=fits[0],replicas=[r[0] for r in results])
    (OUT/"manifest.json").write_text(json.dumps(info,indent=2))
    add_helix()
    print("Checked 99 source frames and 66 one-step pairs, lag", LAG_PS, "ps; fit",len(fits[0]),"C-alpha atoms.")


if __name__=="__main__":
    if "--helix-only" in sys.argv: add_helix()
    else: main()
