# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Replay the signed prime-power detector for the selected B=17 certificate.

Run `uv run replay/selected_raw.py` at the repository root, or supply 23 or
83 to run one discriminant. The program stages the original analytic code,
refined head intervals, height-10,000 intervals and counts from this clone.
It recomputes the tail mass, upper log moment and the signed correction from
all 1,517,020 prime powers with log(n) < 17. It checks the raw variance upper
endpoint used by the separate rank-pair subtraction in selected_tail.py.
The input zero enclosures and counts, and the mathematical explicit-formula
and interpolation arguments, are upstream hypotheses of this replay. The
derivation is in race-three-tail/average-proof.txt in selected-raw-inputs.zip.
"""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
CODE_PACKET_HASH = "cfafb85a47b165da46e34611be1ec92cde31ceb6c86c29838a7ac573b85aeecd"
HEIGHT_HASHES = {
    "certified23-chi-10000.json": "271ef8462f452e0468bb1c242dcc403c34d0cce8d96f14aa3bae806e5cfed908",
    "high23-chi-10000.json": "bb0bbf273514dbd11424c1c164655bcf44536f34453e7ecc9bb65551540a093e",
    "certified23-f-10000.json": "0befb5f8515db24dd6442e91a38e1f9ea02a4e52d5ddaa9256a9a77a27c010dc",
    "high23-f-10000.json": "abf94faf04b61d5f8f582d67ace42357e6700d5b465c55bfb4dde11094fbb93c",
    "certified83-chi-10000.json": "ba67c7ea65acd89fbcc3afae95632b66897a1da21415efc141a22ad1dd91803b",
    "high83-chi-10000.json": "04e7b3ac2dfd87384bba566769db59d9932df7fb9aa09c823ed3448567ef6412",
    "certified83-f-10000.json": "ce7724b450cefca1f8cee8e251aeefaa061d148a627e5ba5e73e492833c0b10a",
    "high83-f-10000.json": "d9d35a6e621c8a1aacbf34d25981b4d05278ec699d489a775a7077687e056c8f",
}
RAW_CEILINGS = {
    23: Fraction(1611270042474209, 10**19),
    83: Fraction(916980169195579, 5 * 10**18),
}


def checked(raw, expected, name):
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return raw


def verify_head_boxes(directory, disc):
    """Link every 105-decimal detector interval to its finer certified box."""
    archive_name = "selected-finite-data.zip" if disc == 23 else "bulk-data.zip"
    with ZipFile(HERE / archive_name) as archive:
        for tag in ("chi", "f"):
            if disc == 23:
                member = "roots23-f-2400-p450.json" if tag == "f" else "roots23-chi-5000-p450.json"
            else:
                member = f"repo/research-ultra-1643/arithmetic/roots83-{tag}-5000-p650.json"
            fine = json.loads(archive.read(member))
            name = f"roots{disc}-{tag}-2400-p105.json"
            detector = json.loads((directory / "race-three-lower" / name).read_bytes())
            ratio, remainder = divmod(fine["scale"], detector["scale"])
            if remainder or ratio <= 1 or (detector["radius"], fine["radius"]) != (1, 1):
                raise ValueError(f"{name}: incompatible scales or radii")
            cut = 2400 * fine["scale"]
            if any(abs(t - cut) <= 1 for t in fine["ticks"]):
                raise ValueError(f"{name}: a fine box crosses the cutoff")
            ticks = (t for t in fine["ticks"] if t < cut)
            for t, center in zip(ticks, detector["ticks"], strict=True):
                if abs(t - center * ratio) + 1 > ratio:
                    raise ValueError(f"{name}: refined zero escapes detector interval")


def stage(directory, disc):
    raw = (HERE / "selected-raw-inputs.zip").read_bytes()
    with ZipFile(BytesIO(checked(raw, CODE_PACKET_HASH, "analytic source packet"))) as packet:
        packet.extractall(directory)
    verify_head_boxes(directory, disc)
    dest = directory / "race-three-high"
    dest.mkdir()
    with ZipFile(HERE / "selected-finite-data.zip") as finite:
        for tag in ("chi", "f"):
            for kind in ("certified", "high"):
                name = f"{kind}{disc}-{tag}-10000.json"
                if disc == 23:
                    data = finite.read(name)
                else:
                    data = (HERE / "evidence" / "old-work" / "race-three-high" / name).read_bytes()
                (dest / name).write_bytes(checked(data, HEIGHT_HASHES[name], name))


def run(disc):
    with TemporaryDirectory(prefix="race-b17-") as temp:
        work = Path(temp)
        stage(work, disc)
        # -I keeps user Python paths and optimisation settings out of the
        # historical calculation. The original modules are siblings of average.py.
        entry = work / "race-three-tail" / "average.py"
        bootstrap = (
            "import runpy, sys; from pathlib import Path; "
            "sys.argv = sys.argv[1:]; sys.path.insert(0, str(Path(sys.argv[0]).parent)); "
            "runpy.run_path(sys.argv[0], run_name='__main__')"
        )
        argv = [sys.executable, "-I", "-B", "-c", bootstrap, str(entry),
                str(disc), "17", "--height", "10000"]
        print(f"D=-{disc}, recomputing the B=17 detector from height-10000 intervals", flush=True)
        # Stream progress while keeping only the single variance interval.
        pattern = re.compile(
            rf"^{disc} 17\.0 prime correction .* high variance upper "
            r"\[([^ ]+) \+/- ([^\]]+)\]$"
        )
        readings = []
        with subprocess.Popen(argv, cwd=work, text=True, stdout=subprocess.PIPE) as child:
            for line in child.stdout:
                print(line.rstrip(), flush=True)
                match = pattern.fullmatch(line.rstrip())
                if match:
                    mid, radius = map(Fraction, match.groups())
                    if radius < 0:
                        raise ValueError("negative ball radius")
                    readings.append(mid + radius)
            if child.wait():
                raise RuntimeError(f"the D=-{disc} analysis exited with {child.returncode}")
        if len(readings) != 1 or not 0 < readings[0] <= RAW_CEILINGS[disc]:
            raise ValueError(f"D=-{disc} detector exceeds the selected raw ceiling: {readings}")
        print(f"PASS D=-{disc}: raw variance <= {readings[0]} <= {RAW_CEILINGS[disc]}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("discriminant", nargs="?", type=int, choices=(23, 83))
    choice = parser.parse_args().discriminant
    for disc in ((23, 83) if choice is None else (choice,)):
        run(disc)
