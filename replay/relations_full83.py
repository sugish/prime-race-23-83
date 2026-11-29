# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=2,<3"]
# ///
"""Recompute the selected -83 quartic and mixed exclusions from the zero boxes.

Run 'uv run replay/relations_full83.py' at the repository root. The two
searches can also be run separately. See relations_full83.md for the proof.
"""

import argparse
import gzip
import itertools
import json
import time
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from selected_relations import centered, exclude_external, filters, ordinates, require


HERE = Path(__file__).resolve().parent
S = 1 << 50
MASK = S - 1


def pair_states(n):
    """Encode each integer vector of l1 norm <= 2 exactly once."""
    require(2 * n + 1 < 2**16, "uint16 index overflow")
    size = 1 + 2 * n + 2 * n**2
    left = np.zeros(size, dtype=np.uint16)
    right = np.zeros_like(left)
    left[1:2*n+1] = np.arange(1, 2*n+1, dtype=np.uint16)
    start = 2 * n + 1
    for i in range(n):
        for a, b in itertools.product((0, 1), repeat=2):
            first = i + (a != b)  # exclude only the canceled +e_i -e_i
            end = start + n - first
            left[start:end] = 2*i + 1 + a
            right[start:end] = 2*np.arange(first, n, dtype=np.uint16) + 1 + b
            start = end
    require(start == size, "state enumeration")
    return left, right


def residues(scale, head, qs, low, high, degree, terms):
    bounds = []
    for q in qs:
        peak = max(abs(centered(q*t, scale)) for t in head)
        width = degree*peak + (degree+terms)*abs(q)
        if 2*width < scale:
            bounds.append((width, q))
    bounds.sort()
    radius = [w*S//scale + 5 for w, _ in bounds]
    signs = np.zeros((len(bounds), 1 + 2*len(low)), np.int64)
    targets = np.empty((len(bounds), len(high)), np.int64)
    for j, (_, q) in enumerate(bounds):
        signs[j, 1::2] = [(q*t % scale)*S//scale for t in low]
        signs[j, 2::2] = -signs[j, 1::2] & MASK
        targets[j] = [(q*t % scale)*S//scale for t in high]
    return radius, signs, targets


def torus_distance(delta):
    return np.abs(((delta + S//2) & MASK) - S//2)


def quartic(states, radius, signs):
    """Split four signed residual terms into two distinct pair states."""
    left, right = states
    total = len(left)
    require(total < 2**32 and len(radius) >= 11, "quartic grid dimensions")
    dim, partitions, unit = 11, 12, S//8
    shifts = [(2*j+1)*unit//(2*partitions) for j in range(partitions//2)]
    all_shifts = shifts + [unit-1-s for s in reversed(shifts)]
    spacing = min((all_shifts[(i+1) % partitions]-v) % unit for i, v in enumerate(all_shifts))
    require(spacing > max(radius[:dim]), "insufficient partition spacing")

    def coord(j, idx):
        return (signs[j, left[idx]] + signs[j, right[idx]]) & MASK

    comparisons = []
    for shift in shifts:
        buckets = [[] for _ in range(8)]
        for start in range(0, total, 300_000):
            sl = slice(start, min(start+300_000, total))
            shard = ((coord(0, sl) + shift) & MASK) >> 47
            counts = np.bincount(shard, minlength=8)
            ids = np.argsort(shard, kind="stable").astype(np.uint32) + start
            offset = 0
            for k, count in enumerate(counts):
                if count:
                    buckets[k].append(ids[offset:offset+count])
                offset += count
        compared = seen = 0
        for bucket in buckets:
            if not bucket:
                continue
            ids = np.concatenate(bucket)
            bucket.clear()
            seen += len(ids)
            keys = np.zeros(len(ids), np.int64)
            for j in range(dim):
                keys = (keys << 3) | (((coord(j, ids)+shift) & MASK) >> 47)
            order = np.argsort(keys)
            keys, ids = keys[order], ids[order]
            for lag in range(1, len(ids)):
                hits = np.flatnonzero(keys[:-lag] == keys[lag:])
                if not len(hits):
                    break
                a, b = ids[hits], ids[hits+lag]
                compared += len(a)
                for j, r in enumerate(radius):
                    near = torus_distance(coord(j, a) - coord(j, b)) <= r
                    a, b = a[near], b[near]
                    if not len(a):
                        break
                require(not len(a), "unresolved distinct quartic states")
        require(seen == total, "missing states")
        comparisons.append(compared)
        print(f"Quartic partition {len(comparisons)}/6: {compared:,} candidates", flush=True)
    return comparisons


def mixed(states, radius, signs, high):
    """Compare each low pair state to a single positive high ordinate."""
    left, right = states
    require(len(radius) >= 3, "mixed grid dimensions")
    shift = [max(32, (2*r).bit_length()) for r in radius[:3]]
    bins = [S >> s for s in shift]
    require(min(bins) > 1 and bins[0]*bins[1]*bins[2] < 2**63, "mixed grid capacity")

    def pack(x, y, z):
        return (x*bins[1]+y)*bins[2]+z

    grid = defaultdict(list)
    for i in range(high.shape[1]):
        axes = []
        for j, s in enumerate(shift):
            v, r = int(high[j, i]), radius[j]
            axes.append({k % bins[j] for k in range((v-r) >> s, ((v+r) >> s)+1)})
        for cell in itertools.product(*axes):
            grid[pack(*cell)].append(i)
    keys = np.array(sorted(grid), np.int64)
    counts = np.array([len(grid[int(k)]) for k in keys], np.int64)
    starts = np.r_[0, np.cumsum(counts)[:-1]]
    targets = np.concatenate([np.array(grid[int(k)], np.int32) for k in keys])
    compared = 0
    for start in range(0, len(left), 350_000):
        a, b = left[start:start+350_000], right[start:start+350_000]
        coords = [((signs[j,a]+signs[j,b]) & MASK) >> s for j,s in enumerate(shift)]
        cell = pack(*coords)
        pos = np.minimum(np.searchsorted(keys, cell), len(keys)-1)
        hits = np.flatnonzero(keys[pos] == cell)
        for offset in range(int(counts[pos[hits]].max(initial=0))):
            ids = hits[counts[pos[hits]] > offset]
            target = targets[starts[pos[ids]]+offset]
            compared += len(ids)
            for j, r in enumerate(radius):
                if not len(ids):
                    break
                near = torus_distance(signs[j,a[ids]] + signs[j,b[ids]] - high[j,target]) <= r
                ids, target = ids[near], target[near]
            require(not len(ids), "unresolved mixed state")
    print(f"Mixed grid: {compared:,} candidates", flush=True)
    return compared


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--part", choices=["all", "four", "mixed"], default="all")
    ap.add_argument("--sample", action="store_true", help="use only 32 low and 64 high external ordinates")
    args = ap.parse_args()
    started = time.monotonic()
    with ZipFile(HERE / "bulk-data.zip") as z:
        scale, head, rest = ordinates(83, 120, 650, z)
    with gzip.open(HERE / "selected_relations.json.gz", "rt", encoding="ascii") as f:
        qs = json.load(f)["83"]
    require(all(abs(t-1500*scale)>1 for t in head+rest) and max(head)+1 < 1500*scale, "cut membership")
    low = [t for t in rest if t < 1500*scale]
    high = [t for t in rest if t > 1500*scale]
    require((len(low), len(high)) == (5196, 15274), "finite population")
    print("Checking head rank and all external singles/pairs through 5,000.", flush=True)
    exclude_external(rest, filters(head, qs, scale), scale)
    if args.sample:
        low, high = low[:32], high[:64]
    states = pair_states(len(low))
    print(f"{len(low):,} low, {len(high):,} high, {len(states[0]):,} pair states.", flush=True)
    if args.part in ("all", "four"):
        rad, signs, _ = residues(scale, head, qs, low, [], 844, 4)
        counts = quartic(states, rad, signs)
        if not args.sample:
            require(counts == [170206,170429,170092,169694,169638,169992], "archived quartic counts")
    if args.part in ("all", "mixed"):
        rad, signs, targets = residues(scale, head, qs, low, high, 842, 3)
        count = mixed(states, rad, signs, targets)
        if not args.sample:
            require(count == 89_054_960, "archived mixed count")
    extent = "sample only" if args.sample else "full selected population"
    print(f"PASS -83 ({args.part}, {extent}) in {time.monotonic()-started:.1f} s", flush=True)


if __name__ == "__main__":
    main()
