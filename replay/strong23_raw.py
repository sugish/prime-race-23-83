# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy>=1.26,<3"]
# ///
"""Recompute the signed, mixed prime-power correction at bandwidth 20 for D=-23."""

import argparse
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
from zipfile import ZipFile

import numpy as np
from flint import arb, arb_poly, ctx

from relations_high23 import HIGH
from selected_raw import stage
from selected_relations import INPUTS, require
from strong23_tail import PRIME_CAP, ball, band_coefficients
from strong23_zeros import real_samples


HERE = Path(__file__).resolve().parent
LIMIT = 485165195  # floor(exp(20)), checked using Arb
ORDER, GRID, GAP, TICK = 48, 2**21, 32, 2**92
TRIPLE = np.dtype([("n", "<u4"), ("p", "<u4"), ("trace", "i1")])
DIGEST = "283eb9119899df5a5de4f392be719c685be62f0c9dad97a7d2d0c2bbd69ddbc0"


def form_mask(lo, hi):
    """Mark exactly the principal norms (u²+23v²)/4 in [lo,hi]."""
    out = np.zeros(hi-lo+1, dtype=bool)
    for v in range(isqrt(4*hi//23)+1):
        dy = 23*v*v
        low = max(0, 4*lo-dy)
        u = isqrt(low)
        u += u*u < low
        u += (v-u) % 2
        end = isqrt(4*hi-dy)
        a = np.arange(u, end+1, 2, dtype=np.int64)
        out[(a*a+dy)//4-lo] = True
    return out


def write_terms(work, limit, shard_count):
    root = isqrt(limit)
    prime = np.ones(root+1, dtype=bool)
    prime[:2] = False
    for p in range(2, isqrt(root)+1):
        if prime[p]:
            prime[p*p::p] = False
    small = [int(p) for p in np.flatnonzero(prime)]
    principal = form_mask(0, root)
    extras = []
    for p in small:
        degree = 0 if p == 23 else 1 if principal[p] else 3 if pow(p, 11, 23) == 1 else 2
        n, k = p*p, 2
        while n <= limit:
            extras.append((n, p, 2 if degree == 0 else 5 if k % degree == 0 else -1))
            n, k = n*p, k+1
    extras.sort()
    extra = np.array(extras, dtype=TRIPLE)
    bounds = [2 + (limit-1)*j//shard_count for j in range(shard_count+1)]
    digest = hashlib.sha256()
    count = 0
    for j, (left, right) in enumerate(zip(bounds, bounds[1:])):
        with (work/f"shard-{j}.bin").open("wb") as stream:
            for lo in range(left, right, 2**19):
                hi = min(right, lo+2**19)-1
                sieve = np.ones(hi-lo+1, dtype=bool)
                for p in small:
                    if p*p > hi:
                        break
                    sieve[max(p*p, ((lo+p-1)//p)*p)-lo::p] = False
                ix = np.flatnonzero(sieve)
                ns = ix+lo
                rows = np.empty(len(ns), dtype=TRIPLE)
                rows["n"] = rows["p"] = ns
                rows["trace"] = np.where(ns == 23, 2, np.where(form_mask(lo, hi)[ix], 5, -1))
                ilo, ihi = np.searchsorted(extra["n"], (lo, hi+1))
                if ihi > ilo:
                    rows = np.sort(np.concatenate((rows, extra[ilo:ihi])), order="n")
                data = rows.tobytes()
                stream.write(data)
                digest.update(data)
                count += len(rows)
    if limit == LIMIT:
        require((count, len(extra), digest.hexdigest()) == (25617272, 2710, DIGEST), "prime-power stream")
    return count


def root_tables():
    with ZipFile(HERE/"selected-finite-data.zip") as low, ZipFile(HERE/"relations_high23_data.zip") as high:
        sources = [(low, *row) for row in INPUTS[23]]
        sources.extend((high, f"roots23-{name}-5000-10000-p450.json", m, HIGH[name][2])
                       for name, m in (("chi", 1), ("f", 2)))
        counts = {1: 0, 2: 0}
        for packet, member, m, digest in sources:
            raw = packet.read(member)
            require(hashlib.sha256(raw).hexdigest() == digest, member)
            rec = json.loads(raw)
            require(rec["scale"] == 10**450 and rec["radius"] == 1, "zero table scale")
            counts[m] += len(rec["ticks"])
            for t in rec["ticks"]:
                require(1 < t < 10000*10**450-1, "detector cutoff")
                yield m, arb(t)/rec["scale"], (arb(1)/rec["scale"]).upper()
        require(counts == {1: 15132, 2: 25275}, "zero counts")


def make_head(work, limit):
    from transform import cardinal

    step = 2*arb.pi()*GAP/GRID
    top = int(arb(limit).log().upper().ceil().unique_fmpz())
    spec = [arb(0) for _ in range(GAP*10000+ORDER+1)]
    mass = arb(0)
    center_err = arb(0)
    checks = [arb(0), arb(0)]
    probes = [arb(2).log(), arb(limit).log()]
    for m, center, rad in root_tables():
        z = center+arb(0, rad)
        w = m/(4+z*z)
        mass += w
        center_err += w*top*rad
        pos = center*GAP
        floor = int(pos.floor().unique_fmpz())
        base = floor-(ORDER//2-1)
        require(base >= 0 and base+ORDER <= len(spec), "frequency stencil")
        for j, v in enumerate(cardinal(pos-base, ORDER)):
            spec[base+j] += w*v
        for i, t in enumerate(probes):
            checks[i] += w*(t*z).cos()
    factor = arb(factorial(ORDER//2)**2)/factorial(ORDER)
    interp = factor*((arb(top)/GAP)**ORDER*mass
                     + ((len(spec)-1)*step/GAP)**ORDER*sum(map(abs,spec)))
    points = int((top/step).upper().ceil().unique_fmpz())+ORDER+1
    # real_samples uses both positive and negative frequencies.
    samples = real_samples([spec[0], *(v/2 for v in spec[1:])], GRID, 0, points)
    require(abs(samples[0]-mass) < arb("1e-22"), "cosine transform at zero")
    ticks = []
    with (work/"head.bin").open("wb") as stream:
        for v in samples:
            a = int((v*TICK).mid().floor().unique_fmpz())
            require(abs(v*TICK-a) < 2, "sample rounding")
            ticks.append(a)
            stream.write(a.to_bytes(16, "little", signed=True))
    lebesgue = arb(factorial(ORDER//2)**2)*2**(ORDER-1)/factorial(ORDER-1)
    radius = center_err+interp+2*lebesgue/TICK
    require(radius < arb("1e-13"), "uniform interpolation error")
    head = Head(ticks)
    for t, direct in zip(probes, checks, strict=True):
        require(head(t).overlaps(direct), "independent direct cosine sum")


class Head:
    def __init__(self, ticks):
        self.ticks = ticks
        self.step = 2*arb.pi()*GAP/GRID
        self.nodes = list(range(-(ORDER//2-1), ORDER//2+1))
        self.cell = None

    def __call__(self, ell):
        u = ell/self.step
        cell = int(u.floor().unique_fmpz())
        if cell != self.cell:
            values = [arb(self.ticks[abs(cell+i)])/TICK for i in self.nodes]
            self.poly = arb_poly.interpolate(self.nodes, values, algorithm="barycentric")
            self.cell = cell
        return self.poly(u-cell) + arb(0, "1e-13")


def packed(v):
    """Enclose an Arb ball by two integers at a common binary scale."""
    return (int((v*2**180).lower().floor().unique_fmpz()),
            int((v*2**180).upper().ceil().unique_fmpz()))


def unpack(pair):
    a, b = pair
    return (arb(a+b)+arb(0, b-a))/2**181


def init_worker(work):
    global HEAD, ARCH, ARCH0, POINTS, WEIGHTS
    ctx.prec = 192
    sys.path.insert(0, str(work/"race-three-tail"))
    data = (work/"head.bin").read_bytes()
    HEAD = Head([int.from_bytes(data[i:i+16], "little", signed=True) for i in range(0, len(data), 16)])
    # arch_cosine is a power series in 1/n times 1/sqrt(n), plus ARCH0/n².
    series = [F(0)]*8
    ARCH0 = F(0)
    for m, start, step in ((1, F(3, 2), 2), (2, F(1, 2), 1)):
        ARCH0 -= m*sum(1/(start+i*step-2) for i in range(4//step))/4
        for k in range(int(start-F(1, 2)), 8, step):
            series[k] += m/((k+F(1, 2))**2-4)
    ARCH = arb_poly([ball(x) for x in series])
    ARCH0 = ball(ARCH0)
    bands = band_coefficients()
    POINTS = [int(arb(b).exp().floor().unique_fmpz()) for b in range(1,21)]
    WEIGHTS = [(ball(sum(-2*c/b for b,c in bands.items() if b >= k)),
                ball(sum(2*c/b**2 for b,c in bands.items() if b >= k))) for k in range(1,21)]


def sum_shard(args):
    from bisect import bisect_left
    from transform import arch_cosine

    work, j, d0 = args
    rows = np.memmap(work/f"shard-{j}.bin", dtype=TRIPLE, mode="r")
    # d0 = g(0) + prime/4, in the Green formula before division by two.
    constant = unpack(d0)
    left = right = total = inv_moment = pos_moment = arb(0)
    triples = (row for i in range(0, len(rows), 65536) for row in rows[i:i+65536].tolist())
    for nn, pp, tr in triples:
        n, p, trace = int(nn), int(pp), int(tr)
        ell = arb(n).log()
        invsqrt = 1/arb(n).sqrt()
        coef = trace*(ell if p == n else arb(p).log())*invsqrt
        n2 = n*n
        left += coef*n2
        right += coef/n2
        if n < 128:
            arch = arch_cosine(n)
        else:
            inv = arb(1)/n
            # The omitted powers start at k=8. Every remaining denominator has modulus >1.
            arch = invsqrt*ARCH(inv)+ARCH0/n2+arb(0,(3*invsqrt*inv**8/(1-inv)).upper())
        a, b = WEIGHTS[bisect_left(POINTS,n)]
        weight = coef*(a+b*ell)
        full = (constant/n2+arch-(left/n2-n2*right)/4)/2
        total += weight*(full-HEAD(ell))
        inv_moment += weight/n2
        pos_moment += weight*n2
    return tuple(map(packed, (left, right, total, inv_moment, pos_moment)))


def launch_shard(args):
    work, j, d0 = args
    subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--worker",
                    str(work), str(j), str(d0[0]), str(d0[1])], check=True)
    return json.loads((work/f"sum-{j}.json").read_text(encoding="ascii"))


def run(jobs, small, workspace):
    ctx.prec = 192
    require(__debug__ and jobs >= 1, "assertions must be enabled and jobs positive")
    require(LIMIT == int(arb(20).exp().floor().unique_fmpz()), "bandwidth cutoff")
    limit = 10000 if small else LIMIT
    start = monotonic()
    if workspace is not None:
        workspace.mkdir()
    with (nullcontext(workspace) if workspace is not None else TemporaryDirectory(prefix="strong23-prime-")) as tmp:
        work = Path(tmp)
        stage(work, 23)
        sys.path.insert(0, str(work/"race-three-tail"))
        from transform import completed_data, exact_cosines, prime_powers

        prime, g0 = completed_data(23)
        count = write_terms(work, limit, jobs)
        print(f"{count} prime powers through {limit}; building the low-zero cosine transform", flush=True)
        make_head(work, limit)
        print(f"Head samples certified after {monotonic()-start:.1f}s; summing {jobs} shards", flush=True)
        args = [(work, j, packed(g0+prime/4)) for j in range(jobs)]
        left = right = total = arb(0)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for data in pool.map(launch_shard, args):
                dl, dr, signed, inv, pos = map(unpack, data)
                total += signed-(left*inv+(prime-right)*pos)/8
                left += dl
                right += dr
        if small:
            init_worker(work)
            direct = arb(0)
            c = band_coefficients()
            for n, coef, ell, exact in exact_cosines(23, prime_powers(23, limit)):
                weight = sum(ball(-2*cb/b)*(1-ell/b) for b,cb in c.items() if ell < b)
                direct += weight*coef*(exact-HEAD(ell))
            require(direct.overlaps(total) and abs(total-direct) < arb("2e-9"), "direct prefix cross-check")
        upper = F(int((total*10**21).upper().ceil().unique_fmpz()), 10**21)
        if not small:
            require(upper <= PRIME_CAP, f"signed prime correction exceeds cap: {upper}")
        print(json.dumps(dict(full=not small, terms=count, signed_upper=str(upper),
                              seconds=round(monotonic()-start,1))), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--jobs", type=int, default=2)
    cli.add_argument("--check", action="store_true", help="compare a short prefix with the original Green formula")
    cli.add_argument("--workdir", type=Path, help="retain intermediate files in a new directory")
    cli.add_argument("--worker", nargs=4, metavar=("DIR", "SHARD", "LOW", "HIGH"), help=argparse.SUPPRESS)
    opt = cli.parse_args()
    if opt.worker:
        directory = Path(opt.worker[0])
        idx, lo, hi = map(int, opt.worker[1:])
        init_worker(directory)
        result = sum_shard((directory, idx, (lo, hi)))
        (directory/f"sum-{idx}.json").write_text(json.dumps(result), encoding="ascii")
        print(f"Summed shard {idx+1}", flush=True)
    else:
        run(opt.jobs, opt.check, opt.workdir)
