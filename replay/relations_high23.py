# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=2,<3"]
# ///
"""Replay the upper selected witness's mixed relation check from 5,000 to 10,000.

From the repository root: uv run replay/relations_high23.py
For an integer combination of the 80 head ordinates with coefficient l1
norm at most 842, this excludes one signed high ordinate together with
zero, one, or two signed low non-head ordinates. The high pair check allows
head l1 norm 844. Both include repeated ordinates after cancellation.
The zero count and high-precision endpoint signs are archived inputs. The
four-exterior-term computation below height 5,000 is a separate check.
"""

import gzip
import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from selected_relations import centered, exclude_external, filters, ordinates, require


HERE = Path(__file__).resolve().parent
GRID = 1 << 50
HEAD_DEGREE = 842
HIGH = {
    "chi": (8117, "271ef8462f452e0468bb1c242dcc403c34d0cce8d96f14aa3bae806e5cfed908",
            "ad4702112bac74b235902da101737eda543d737ca34abd7cf15329594d28f432"),
    "f": (13741, "0befb5f8515db24dd6442e91a38e1f9ea02a4e52d5ddaa9256a9a77a27c010dc",
          "87b1259864ad8231c70f3bb29e014fef63cee7d3bd9141d0d410f2482e9a7acd"),
}


def load():
    data = HERE / "relations_high23_data.zip"
    require(hashlib.sha256(data.read_bytes()).hexdigest() ==
            "d603bddee946d96e164064c76938eebb3828d8a801f6ca3ef48291cc0bd22644", "high-band archive")
    dual = (HERE / "selected_relations.json.gz").read_bytes()
    require(hashlib.sha256(dual).hexdigest() ==
            "18fe906f6772f2e0d05d1f072ad3703003e37ff532d58a1aa290f6d98af9f141", "dual multipliers")
    multipliers = json.loads(gzip.decompress(dual))["23"]
    high = []
    with ZipFile(HERE / "selected-finite-data.zip") as lower, ZipFile(data) as upper:
        scale, head, low = ordinates(23, 80, 450, lower)
        for tag, (count, coarse_digest, tick_digest) in HIGH.items():
            raw = lower.read(f"certified23-{tag}-10000.json")
            fine = upper.read(f"roots23-{tag}-5000-10000-p450.json")
            receipt = json.loads(upper.read(f"authentication-{tag}.json"))
            require(hashlib.sha256(raw).hexdigest() == receipt["coarse_sha256"] == coarse_digest
                    and hashlib.sha256(fine).hexdigest() == receipt["table_sha256"] == tick_digest,
                    f"{tag} source commitments")
            coarse = json.loads(raw, parse_float=Fraction)
            centers, radius = coarse["positive_zeros"], coarse["radius"]
            require(radius > 0 and all(b-a > 2*radius for a, b in itertools.pairwise(centers))
                    and all(abs(t-5000) > radius for t in centers), "coarse boxes")
            coarse_high = [t for t in centers if t > 5000]
            table = json.loads(fine)
            ticks = table["ticks"]
            require(table["scale"] == scale and table["radius"] == 1 and
                    len(ticks) == len(coarse_high) == receipt["new"] == count, "refined band")
            margin, margin_err = map(Fraction, receipt["margin"].strip("[]").split(" +/- "))
            error, error_err = map(Fraction, receipt["uniform_error"].strip("[]").split(" +/- "))
            require(receipt["factor"] == tag and receipt["signed_endpoints"] == 2*count
                    and (receipt["low"], receipt["high"]) == (5000, 10000)
                    and receipt["all"] == len(centers) == receipt["prefix"] + count
                    and receipt["alternating"] is True and receipt["first_left_sign"] in (-1, 1)
                    and margin - margin_err > error + error_err >= 0, "endpoint sign receipt")
            for t, z in zip(ticks, coarse_high):
                require(abs(t - scale*z) + 1 < scale*radius and
                        5000*scale + 1 < t < 10000*scale - 1, "fine box outside coarse box")
            high.extend(ticks)
    ticks = sorted(head + low + high)
    require(len(low) == 18469 and len(ticks) == 40407 and
            all(b-a > 2 for a, b in itertools.pairwise(ticks)), "full zero population")
    # Even a new mass-two zero has smaller amplitude than every head zero.
    require(4*(scale**2 + 4*(max(head)+1)**2) < scale**2 + 4*(5000*scale)**2,
            "high band changes the head")
    return scale, head, low, high, multipliers


def pair_blocks(n, block=160_000):
    """Unsigned 16-bit labels per slot: zero, then +i, -i for each low wave."""
    end = 2*n + 1
    require(end <= 65536, "label overflow")
    labels = np.arange(end, dtype=np.uint32)
    yield labels  # Empty and singleton states have left label zero.
    packed = np.empty(block + end, dtype=np.uint32)
    used = 0
    for a in range(1, end):
        if a % 2:
            packed[used] = (a << 16) + a
            used += 1
            first = a + 2  # (+i,-i) cancels, and (+i,+i) was just included.
        else:
            first = a
        stop = used + end - first
        packed[used:stop] = (a << 16) + labels[first:]
        used = stop
        if used >= block:
            yield packed[:used]
            used = 0
    if used:
        yield packed[:used]


def mixed(head, low, high, scale, multipliers):
    # At a zero relation, the centered residue of the signed three external
    # terms has modulus <= H*max_i|q*t_i mod scale|+(H+3)*|q|. Each tick is
    # within one unit of the true scaled ordinate. Rounding the three modular
    # coordinates to the fixed grid introduces at most three further units.
    widths = sorted((HEAD_DEGREE * max(abs(centered(q*t, scale)) for t in head)
                     + (HEAD_DEGREE + 3)*abs(q), q) for q in multipliers)
    radii = [w*GRID//scale + 5 for w, _ in widths]
    shifts = [max(32, (2*r).bit_length()) for r in radii[:3]]
    bins = [GRID >> s for s in shifts]
    require(len(bins) == 3 and min(bins) > 1 and math.prod(bins) <= 2**23,
            "direct grid dimensions")

    def key(x, y, z):
        return (x*bins[1] + y)*bins[2] + z

    # Compute modular rows lazily. Exact first coordinates are Python integers;
    # only the final 50-bit fixed-grid operations use signed 64-bit arrays.
    low_rows, high_rows = [], []

    def row(j):
        if j == len(low_rows):
            q = widths[j][1]
            signed = np.zeros(1+2*len(low), dtype=np.int64)
            signed[1::2] = [(q*t % scale)*GRID//scale for t in low]
            signed[2::2] = (-signed[1::2]) % GRID
            low_rows.append(signed)
            high_rows.append(np.array([(q*t % scale)*GRID//scale for t in high], dtype=np.int64))
        return low_rows[j], high_rows[j]

    for j in range(3):
        row(j)
    cells, ids = [], []
    for i in range(len(high)):
        axes = []
        for j, (shift, n) in enumerate(zip(shifts, bins)):
            v = int(high_rows[j][i])
            start, stop = (v-radii[j]) >> shift, (v+radii[j]) >> shift
            axes.append(sorted({b % n for b in range(start, stop+1)}))
        for xyz in itertools.product(*axes):
            cells.append(key(*xyz))
            ids.append(i)
    order = np.argsort(cells)
    targets = np.array(ids, dtype=np.int32)[order]
    counts = np.bincount(cells, minlength=math.prod(bins)).astype(np.int32)
    starts = np.cumsum(counts, dtype=np.int32) - counts
    del cells, ids, order
    visited = checked = 0
    for packed in pair_blocks(len(low)):
        x, y = packed >> 16, packed & 65535
        keys = key(*[((low_rows[j][x] + low_rows[j][y]) % GRID) >> s
                     for j, s in enumerate(shifts)])
        sizes = counts[keys]
        hits = np.flatnonzero(sizes)
        for offset in range(int(sizes.max())):
            ix = hits[sizes[hits] > offset]
            tar = targets[starts[keys[ix]] + offset]
            checked += len(ix)
            for j, radius in enumerate(radii):
                if not len(ix):
                    break
                lo, hi = row(j)
                dist = (lo[x[ix]] + lo[y[ix]] - hi[tar] + GRID//2) % GRID - GRID//2
                keep = np.abs(dist) <= radius
                ix, tar = ix[keep], tar[keep]
            require(len(ix) == 0, "unresolved mixed relation")
        visited += len(packed)
    require(visited == 1 + 2*len(low) + 2*len(low)**2, "incomplete two-term coverage")
    return visited, checked


def main():
    scale, head, low, high, qs = load()
    visited, checked = mixed(head, low, high, scale, qs)
    require((visited, checked) == (682244861, 37378673), "archived mixed-triple count")
    print(f"Excluded {checked:,} mixed candidates over {visited:,} streamed states.", flush=True)
    # The mixed check also includes single low terms and allows repeated lows.
    # Two high terms, with both signs and repetitions, are a separate family.
    exclude_external(high, filters(head, qs, scale), scale)
    print(f"Excluded signed singles and pairs among {len(high):,} high ordinates.")


if __name__ == "__main__":
    main()
