"""Recover the measured prior frame for each first Aurora and each KRAS atlas point."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import struct
import sys
import tempfile
import zipfile
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "raw" / "atlas-forecast"
DIST = ROOT / "dist"
sys.path.insert(0, str(ROOT / "raw/kras/deps"))


def aurora_prior(row):
    import h5py
    from aurora_source import Ranges, image_complex
    from aurora_backbone import selection, pdb_text

    key = "aurora-{}-clone{}".format(row["condition"], row["clone"])
    with np.load(ROOT / "raw/aurora" / f"{row['condition']}_clone{row['clone']}.npz") as track:
        target = float(track["times_ps"][0]) - 12500.
    with Ranges(row["url"], row["size"]) as fp, h5py.File(fp, "r") as h5:
        assert h5["time"].attrs["units"] in ("picoseconds", b"picoseconds")
        assert h5["coordinates"].attrs["units"] in ("nanometers", b"nanometers")
        times = h5["time"][:].astype(float)
        fid = int(np.argmin(np.abs(times - target)))
        assert abs(times[fid] - target) < .02
        atoms, take = selection(json.loads(h5["topology"][0]), row["condition"])
        xyz = h5["coordinates"][fid, take.min():take.max()+1][take-take.min()].astype(float)*10
        chains = np.array([a["chain"] for a in atoms])
        ca = np.array([a["name"] == "CA" for a in atoms])
        if row["condition"] == "bound":
            trace = xyz[ca][None].copy()
            image_complex(trace, chains[ca], h5["cell_lengths"][[fid]]*10, h5["cell_angles"][[fid]])
            xyz[chains == "B"] += (trace[0] - xyz[ca])[chains[ca] == "B"][0]
        for name in set(chains):
            backbone = xyz[chains == name].reshape(-1, 4, 3)
            step = np.linalg.norm(backbone[:-1, 2] - backbone[1:, 0], axis=1)
            assert np.all((step > 1.05) & (step < 1.75))
        pdb = ROOT / "raw/aurora-backbone" / key / f"{fid}.pdb"
        pdb.write_text(pdb_text(atoms, xyz, row["url"], fid, times[fid]), encoding="ascii")
        out = dict(fold=key, id=fid, ns=float(times[fid])/1000, url=row["url"],
                   pdb_sha256=hashlib.sha256(pdb.read_bytes()).hexdigest())
        print(key, fid, flush=True)
        return out


def checked_record(data, size):
    if data[:4] != b"DESM" or len(data) != size or struct.unpack(">I", data[8:12])[0] != size:
        raise ValueError("Incomplete or invalid DTR frame")
    return data


def retrieve_records(member, wanted, index):
    import kras_source as source
    from kras_forecast_source import frame_key

    paths = {i: RAW / "records" / f"{i}.dtr" for i in wanted}
    keys = {i: frame_key(index, i) for i in paths}
    if all(path.exists() and checked_record(path.read_bytes(), keys[i][2]) for i, path in paths.items()):
        return
    # DEFLATE members contain 260 consecutive source frames. Stream and verify
    # the complete member's CRC; retain only records requested by the DTR index.
    reader = source.RemoteZip()
    reader.seek(member.header_offset)
    local = reader.read(1024)
    n, extra = struct.unpack("<HH", local[26:30])
    assert local[:4] == b"PK\x03\x04" and local[30:30+n].decode() == member.filename
    assert member.compress_type == zipfile.ZIP_DEFLATED
    start = member.header_offset + 30 + n + extra
    end = start + member.compress_size - 1
    interval = f"{start}-{end}"
    kept = {i: bytearray() for i in paths}
    offset = crc = 0
    decoder = zlib.decompressobj(-15)
    try:
        with reader.session.get(source.URL+"?range="+interval, headers={"Range":"bytes="+interval},
                                stream=True, timeout=(30, 120)) as response:
            response.raise_for_status()
            assert response.status_code == 206 and response.headers["Content-Range"] == f"bytes {interval}/{source.SIZE}"
            for compressed in response.iter_content(1024*1024):
                chunk = decoder.decompress(compressed)
                for i, (_, p, size) in keys.items():
                    lo, hi = max(offset, p), min(offset+len(chunk), p+size)
                    if lo < hi:
                        kept[i].extend(chunk[lo-offset:hi-offset])
                crc = zlib.crc32(chunk, crc)
                offset += len(chunk)
        assert decoder.eof and not decoder.unused_data and offset == member.file_size and crc == member.CRC
        for i, path in paths.items():
            tmp = path.with_suffix(".part")
            tmp.write_bytes(checked_record(kept[i], keys[i][2]))
            tmp.replace(path)
        print("Recovered source record(s)", wanted, flush=True)
    finally:
        reader.session.close()


def kras(cached=False):
    import kras_source as source
    from kras_forecast_source import frame_key
    from export_frames import write_frame
    from mdtraj.formats import DTRTrajectoryFile

    folder = source.ROOT / source.DTR_NAME
    index = (folder / "timekeys").read_bytes()
    assert struct.unpack(">4sII", index[:12]) == (b"DESK",260,24)
    records = RAW / "records"
    records.mkdir(parents=True, exist_ok=True)
    clicks = sorted(int(p.stem.split("-")[0]) for p in (DIST/"frames/kras").glob("*-heavy.pdb"))
    assert clicks == list(range(0, 9881, 260))
    missing = [12] + [i-12 for i in clicks[1:]]
    if not cached:
        remote = source.RemoteZip()
        with zipfile.ZipFile(remote) as archive:
            assert zlib.crc32(index) == archive.getinfo(source.DTR_NAME+"/timekeys").CRC
            assert zlib.crc32((source.ROOT/source.CMS).read_bytes()) == archive.getinfo(source.CMS).CRC
            tasks = [(archive.getinfo(source.DTR_NAME+f"/frame{block:09d}"),
                      [i for i in missing if i//260 == block], index) for block in sorted({i//260 for i in missing})]
            with ThreadPoolExecutor(max_workers=6) as pool:
                jobs = [pool.submit(retrieve_records, *task) for task in tasks]
                for job in jobs:
                    job.result()
        remote.session.close()
    archived = json.loads((ROOT/"raw/kras-forecast/source1/extraction.json").read_text())
    assert archived["archive"] == source.URL and archived["replica"] == 1
    assert archived["timekeys_sha256"] == hashlib.sha256(index).hexdigest()
    assert archived["cms_sha256"] == hashlib.sha256((source.ROOT/source.CMS).read_bytes()).hexdigest()
    kept, topology = source.select_atoms()
    ligand = set(topology["ligand_indices"])
    dataset = dict(pdbAtoms=[dict(a,hetero=i in ligand) for i,a in enumerate(topology["atoms"])],
                   source=source.URL, bonds=topology["bonds"])
    out = DIST/"frames/kras-fcast-replica1"
    tmp_folder = tempfile.TemporaryDirectory(dir=RAW,prefix="dtr-")
    tmp = Path(tmp_folder.name)
    for name in ("metadata","clickme.dtr"):
        shutil.copyfile(folder/name, tmp/name)
    meta = {}
    # Put exact records in a small indexed DTR. Preserve original times and
    # sizes. Only their byte offsets and grouping change; coordinates are untouched.
    ids = sorted(missing + clicks)
    keys = bytearray(index[:12])
    with (tmp/"frame000000000").open("wb") as bundle:
        for i in ids:
            stamp, orig_offset, size = frame_key(index, i)
            path = records/f"{i}.dtr" if i in missing else folder/f"frame{i//260:09d}"
            data = checked_record(path.read_bytes(), size)
            # This independent copy of simulation time lives inside the
            # checksummed source payload, separately from the DTR index.
            fields = struct.unpack_from(">24I", data)
            names = fields[4] + fields[14] + fields[15]
            scalar_data = names + fields[16]
            assert data[names:names+14] == b"CHEMICAL_TIME\x00"
            assert struct.unpack_from("<d",data,scalar_data)[0] == stamp
            key = bytearray(index[12+24*i:12+24*(i+1)])
            struct.pack_into(">II",key,8,bundle.tell(),0)
            keys.extend(key)
            bundle.write(data)
            meta[str(i)] = dict(ns=stamp/1000,sha256=hashlib.sha256(data).hexdigest())
    (tmp/"timekeys").write_bytes(keys)
    with DTRTrajectoryFile(str(tmp)) as traj:
        for pos, i in enumerate(ids):
            traj.seek(pos)
            frames, times, _, _ = traj.read(n_frames=1, atom_indices=kept)
            assert abs(float(times[0])-meta[str(i)]["ns"]*1000) < 1.1
            xyz = frames[0].astype(float)
            a, b = topology["tether"]
            bond = np.linalg.norm(xyz[a]-xyz[b])
            assert 1.65 < bond < 2.02
            meta[str(i)]["tether_A"] = float(bond)
            if i in clicks:
                path = DIST/"frames/kras"/f"{i}-heavy.pdb"
                previous = np.array([[float(s[p:p+8]) for p in (30,38,46)] for s in path.read_text().splitlines()
                                     if s.startswith(("ATOM  ","HETATM"))])
                np.testing.assert_allclose(xyz,previous,atol=.000501,rtol=0)
            write_frame(out/f"{i}.pdb",dataset,dict(id=i,xyz=xyz))
    tmp_folder.cleanup()
    (RAW/"kras-pairs.json").write_text(json.dumps(dict(archive=source.URL,replica=1,frames=meta,
        pairs=[[i-12,i] if i else [0,12] for i in clicks]),indent=2))
    print("Verified",len(ids),"source records and",len(clicks),"atlas points",flush=True)


if __name__ == "__main__":
    RAW.mkdir(parents=True, exist_ok=True)
    if sys.argv[1:] == ["aurora"]:
        source_rows = json.loads((ROOT/"raw/aurora/files.json").read_text())
        with ThreadPoolExecutor(max_workers=6) as pool:
            aurora = list(pool.map(aurora_prior,source_rows))
        (RAW/"aurora-priors.json").write_text(json.dumps(aurora,indent=2))
    elif sys.argv[1:] in (["kras"],["kras","--cached"]):
        kras(cached="--cached" in sys.argv)
    else:
        raise SystemExit("Specify aurora or kras.")
