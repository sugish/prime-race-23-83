# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Re-evaluate radius-one 650-decimal zero boxes for the selected -83 tables."""

import argparse
import hashlib
import json
import time
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from zipfile import ZipFile

from refined83_engine import direct_endpoints, fft_endpoints, require
from selected_relations import INPUTS


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--family", choices=("chi", "f"), required=True)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--all", action="store_true", help="check every interval by blocked FFT")
    mode.add_argument("--index", type=int, default=1, help="one-based direct check (default 1)")
    args = cli.parse_args()
    start = time.monotonic()
    name, _, digest = INPUTS[83][0 if args.family == "chi" else 1]
    with ZipFile(Path(__file__).with_name("bulk-data.zip")) as z:
        raw = z.read("repo/research-ultra-1643/arithmetic/" + name)
    require(hashlib.sha256(raw).hexdigest()==digest, "table hash")
    data = json.loads(raw)
    ticks, scale = data["ticks"], data["scale"]
    require(scale==10**650 and data["radius"]==1, "interval scale")
    require(len(ticks)==(8035 if args.family=="chi" else 12555), "table length")
    require(all(t+2<u for t,u in pairwise(ticks)), "overlapping intervals")
    require(1<ticks[0] and ticks[-1]+1<5000*scale, "table height")
    coarse_path = (Path(__file__).resolve().parent / "evidence" / "old-work" /
                   "race-three-high" / f"certified83-{args.family}-10000.json")
    coarse_raw = coarse_path.read_bytes()
    coarse_hash = ("ba67c7ea65acd89fbcc3afae95632b66897a1da21415efc141a22ad1dd91803b"
                   if args.family=="chi" else
                   "ce7724b450cefca1f8cee8e251aeefaa061d148a627e5ba5e73e492833c0b10a")
    require(hashlib.sha256(coarse_raw).hexdigest()==coarse_hash, "coarse table hash")
    coarse = json.loads(coarse_raw, parse_float=Fraction)
    centers, radius = coarse["positive_zeros"], coarse["radius"]
    require(radius>0 and all(y-x>2*radius for x,y in pairwise(centers))
            and all(abs(x-5000)>radius for x in centers), "coarse intervals")
    low = [x for x in centers if x<5000]
    require(len(low)==len(ticks) and all(abs(t-scale*x)+1 <= scale*radius
            for t,x in zip(ticks,low)), "refinement-to-coarse containment")
    if args.all:
        results = fft_endpoints(83, args.family, scale, ticks)
        first = 1
        expected = len(ticks)
    else:
        require(1<=args.index<=len(ticks), "index outside table")
        first = args.index
        expected = 1
        results = [direct_endpoints(83, args.family, scale, ticks[first-1])]
    count, minimum = 0, None
    for index, (left, right) in enumerate(results, first):
        positive = index % 2 == 1
        require((left>0 and right<0) if positive else (left<0 and right>0),
                f"uncertified endpoint signs at index {index}")
        lower = min(abs(left).lower(), abs(right).lower())
        minimum = lower if minimum is None else min(lower, minimum)
        count += 1
        if not args.all:
            print(f"Box {index}: left {left.str(12)}, right {right.str(12)}", flush=True)
        elif index % 1000 == 0:
            print(f"{index}/{expected} boxes", flush=True)
    require(count==expected, "incomplete endpoint scan")
    print(f"PASS D=-83 {args.family}: {count:,} signed boxes in {time.monotonic()-start:.1f} s; "
          f"minimum endpoint absolute bound {minimum.str(12)}.", flush=True)


if __name__=="__main__":
    main()
