"""Extract exact GWOSC samples through read-only HTTP ranges. No resampling."""
import argparse
import io
import json
import re
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np

DATA = Path("data")
NAMES = ["GW150914", "GW151226", "GW170104", "GW170814", "GW190521_074359"]
START, LENGTH, FS = 1792, 512, 4096


def catalog(name):
    return next(iter(json.loads((DATA / (name + ".json")).read_text())["events"].values()))


def source(name, det):
    return next(s for s in catalog(name)["strain"] if s["format"] == "hdf5"
                and s["sampling_rate"] == FS and s["duration"] == 4096 and s["detector"] == det)


class Remote(io.RawIOBase):
    def __init__(self, url):
        self.url, self.pos, self.size = url, 0, None
        self.blocks = {}
        self.fetch(0, 262144)

    def fetch(self, pos, size):
        end = pos + size - 1
        if self.size:
            end = min(self.size - 1, end)
        dest = (DATA/"ranges") / (self.url.split("/")[-1] + f".{pos}-{end}")
        if not dest.exists():
            reply = subprocess.check_output(["curl", "-fsSL", "--retry", "4", "--max-time", "150",
                                             "--range", f"{pos}-{end}", "-D", "-", self.url])
            hdr, body = reply[:-(end-pos+1)], reply[-(end-pos+1):]
            match = re.search(rb"content-range: bytes (\d+)-(\d+)/(\d+)", hdr, re.I)
            if not match or tuple(map(int, match.groups()[:2])) != (pos, end):
                raise IOError("Range response mismatch")
            dest.write_bytes(str(int(match[3])).encode()+b"\n"+body)
        total, body = dest.read_bytes().split(b"\n", 1)
        assert len(body) == end-pos+1 and self.size in (None, int(total))
        self.size = int(total)
        self.blocks[pos] = body

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = [0, self.pos, self.size][whence] + offset
        return self.pos

    def readinto(self, buf):
        start, end = self.pos, self.pos + len(buf)
        for p, b in self.blocks.items():
            if p <= start and end <= p + len(b):
                buf[:] = b[start-p:end-p]
                self.pos = end
                return len(buf)
        self.fetch(start, max(len(buf), 65536 if len(buf) < 5000 else 3*1024**2))
        return self.readinto(buf)


def extract(pair):
    name, det, compare = pair
    file = DATA / f"{name}-{det}.npz"
    if file.exists() and not compare:
        return
    s = source(name, det)
    reader = Remote(s["url"])
    with h5py.File(reader, "r") as f:
        assert f["meta/GPSstart"][()] == s["GPSstart"]
        assert f["meta/Detector"][()].decode() == det
        assert f["strain/Strain"].attrs["Xspacing"] == 1/FS
        rows = {"start": s["GPSstart"] + START}
        for key, group, title in [("dq","simple","DQ"), ("inj","injections","Inj")]:
            group = f["quality/"+group]
            rows[key] = group[title+"mask"][START:START+LENGTH]
            rows[key+"_names"] = group[title+"Shortnames"][:].astype("U")
        rows["strain"] = f["strain/Strain"][START*FS:(START+LENGTH)*FS]
    if compare:
        with np.load(file) as saved:
            assert set(saved.files) == set(rows)
            for key in rows:
                np.testing.assert_array_equal(saved[key], rows[key])
        print("Source verified", file, flush=True)
        return
    np.savez(file, **rows)
    print("Extracted", file, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true", help="Check existing arrays against GWOSC ranges")
    args = parser.parse_args()
    (DATA/"ranges").mkdir(exist_ok=True)
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(extract, [(n,d,args.compare) for n in NAMES for d in ("H1", "L1")]))
