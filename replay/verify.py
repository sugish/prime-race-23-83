"""Verify the published evidence, then reproduce either four-percent calculation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
MANIFEST_SHA256 = "4c13a59980db20de2870e5b938dbb6269f68517eafa2af95d7c2b8c0d03421f4"
BULK_SHA256 = "1dc80308086627255f8444a42aa5769da4479730c2675d0d2294f48f815f1c68"


def check(data, expected, name):
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return data


def run(sparse):
    evidence = HERE / "evidence"
    m = check((evidence / "manifest.json").read_bytes(), MANIFEST_SHA256, "manifest.json")
    manifest = json.loads(m)
    bulk = HERE / "bulk-data.zip"
    check(bulk.read_bytes(), BULK_SHA256, bulk.name)
    with TemporaryDirectory(prefix="prime-races-") as tmp, ZipFile(bulk) as z:
        root = Path(tmp)
        heavy = set(z.namelist())
        if len(heavy) != len(z.infolist()) or not heavy <= set(manifest):
            raise ValueError("bulk archive member list differs")
        for name, expected in manifest.items():
            data = z.read(name) if name in heavy else (evidence / name).read_bytes()
            target = root / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(check(data, expected, name))
        (root / "manifest.json").write_bytes(m)
        args = [sys.executable, "-I", "-B", str(root / "replay_short.py")]
        if sparse:
            args.append("--sparse")
        # The child additionally enforces a read boundary around the temporary tree
        # and its installed Python environment, and checks its result against the receipt.
        subprocess.run(args, cwd=root, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sparse", action="store_true",
                        help="recompute the lower projection using interval arithmetic")
    args = parser.parse_args()
    run(args.sparse)
