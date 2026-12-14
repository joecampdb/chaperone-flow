"""Recover a small, source-indexed subset of four open p38alpha Desmond runs.

Optional fixture preparation; running the distributed examples needs no network.
"""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import struct
import zipfile

import numpy as np
import kras_source as source
from kras_forecast_source import frame_key, fetch_prefix

SOURCE_RUNS = [
    ("4572444", "Cmpd1_Rep1.zip", 1730832359),
    ("4572444", "Cmpd1_Rep2.zip", 1743616722),
    ("4561797", "Cmpd2_Rep1.zip", 1781851800),
    ("4561797", "Cmpd2_Rep2.zip", 1817173539),
]
CACHE = Path(__file__).resolve().parent / "raw" / "p38-pair"
EXPECTED = Path(__file__).resolve().parent / "examples" / "p38" / "source-hashes.json"


def verify_source(dest):
    hashes = json.loads(EXPECTED.read_text(encoding="ascii"))[dest.name]
    for file, expected in hashes.items():
        with (dest / file).open("rb") as reader:
            actual = hashlib.file_digest(reader, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"Unexpected SHA-256 for {dest / file}")


def fetch_run(spec):
    record, filename, archive_size = spec
    source.URL = f"https://zenodo.org/records/{record}/files/{filename}"
    source.SIZE = archive_size
    dest = CACHE / Path(filename).stem
    dest.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(source.RemoteZip()) as archive:
        members = [m for m in archive.infolist() if "__MACOSX" not in m.filename]
        for suffix in ("out.cms", "/timekeys", "/metadata", "/clickme.dtr"):
            match, = (m for m in members if m.filename.endswith(suffix))
            path = dest / Path(match.filename).name
            if not path.exists():
                path.write_bytes(archive.read(match))
        key, = (m for m in members if m.filename.endswith("/timekeys"))
        blocks = [m for m in members if m.filename.startswith(key.filename.rsplit("/",1)[0] + "/frame")]
    idx = (dest / "timekeys").read_bytes()
    stride = struct.unpack_from(">I", idx, 4)[0]
    times = np.array([frame_key(idx, f)[0] for f in range((len(idx)-12)//24)])
    meta = dict(record=record, archive=filename, frames=len(times), stride=stride,
                start_ps=times[0], stop_ps=times[-1], dt_ps=float(np.median(np.diff(times))))
    print(filename, meta, flush=True)
    # Use a contiguous early window on purpose, for testing interoperability.
    # The source frame IDs remain the same as the zero-based subset file IDs.
    count = 16
    if count > stride or len(times) < count:
        raise ValueError("The chosen source window does not fit in block zero")
    block, = (m for m in blocks if Path(m.filename).name == "frame000000000")
    _, offset, length = frame_key(idx, count-1)
    fetch_prefix(block, dest / "frame000000000", offset + length)
    verify_source(dest)
    (dest / "source.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch_run, SOURCE_RUNS))
