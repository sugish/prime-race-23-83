# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=2,<3"]
# ///
"""Bounded relation replay for the strong D=-23 witness through height 10,000.

See strong23_relations.md for the exact supports and reproduction commands.
"""

import argparse
import ctypes
from contextlib import contextmanager, nullcontext
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from relations_high23 import HIGH, load, pair_blocks
from relations_quartic23 import compile_checker, self_test
from selected_relations import INPUTS, centered, full_rank, require


N, M = 1300, 39027
GRID = 65536
QUARTIC_COUNTS = [153975699, 153965542, 153950557, 153942814, 153924432]
SEXTIC_COUNTS = [143054953, 143051739, 143044517, 143069749]
QUARTIC_DIGEST = "2437526239f2157f49e627ba0086d0e9cd2a6beb47b5442198c2eb894617c40a"
SEXTIC_DIGEST = "6aa3912eaca1cbad5ff9de65dec1b0a4bfda5a7b5305c635f54db93316dc6bc0"
LABEL_DIGEST = "f821df5b304bcf50dcfef6d6e150c345894f5b1812bcd56b69a6d002aae8c045"
INNER_DIGEST = "c05a09b4348a0bd19f00a53e78bc3239417889a0f0cd70b3188e076a9ba7d97c"


def label_digest(labels):
    return hashlib.sha256(str(labels).encode("ascii")).hexdigest()


def ordered_inputs():
    scale, head, low, high, multipliers = load()
    masses = {}
    with ZipFile(HERE / "selected-finite-data.zip") as archive:
        for name, mass, _ in INPUTS[23]:
            masses.update(dict.fromkeys(json.loads(archive.read(name))["ticks"], mass))
    start = 0
    for tag, (count, _, _) in HIGH.items():
        masses.update(dict.fromkeys(high[start:start+count], {"chi": 1, "f": 2}[tag]))
        start += count
    require(start == len(high) and set(masses) == set(head + low + high), "ordinate labels")
    square = scale**2

    def key(tick, shift=0):
        return (4 // masses[tick]**2) * (square + 4*(tick+shift)**2)

    labels = sorted(masses, key=key)
    require(all(key(a, 1) < key(b, -1) for a, b in itertools.pairwise(labels)),
            "ordering must hold throughout the certified boxes")
    external = labels[80:]
    require(labels[:80] == head and len(external) == N+M
            and label_digest(external) == LABEL_DIGEST
            and label_digest(external[:N]) == INNER_DIGEST, "ordered population")
    return scale, head, external, multipliers


def coordinates(inputs, mode):
    scale, head, labels, multipliers = inputs
    degree, terms = (1014, 4) if mode == "quartic" else (1016, 6)
    rows, filters = [], []
    for q in multipliers:
        residues = [centered(q*t, scale) for t in head]
        peak = max(map(abs, residues))
        require(degree*(peak+abs(q)) < scale, "homogeneous bound")
        rows.append(residues+[-q])
        filters.append((degree*peak + (degree+terms)*abs(q), q))
    full_rank(rows)
    filters.sort()
    require(len(filters) == 81 and 2*filters[-1][0] < scale, "modular filters")
    coord = np.zeros((len(filters), 2*len(labels)+1), dtype=np.uint16)
    radii = []
    for i, (bound, q) in enumerate(filters):
        if mode == "quartic":
            coord[i, 1::2] = [(q*t % scale)*GRID//scale for t in labels]
            radii.append(bound*GRID//scale + 5)
        else:
            # Nearest 16-bit tick, obtained from the archived floored 50-bit grid.
            coord[i, 1::2] = [((((q*t % scale) << 50)//scale + (1 << 33)) >> 34) % GRID
                              for t in labels]
            radii.append((((bound << 50)//scale + 8) >> 34) + 3)
        coord[i, 2::2] = -coord[i, 1::2]
    return coord, radii


def write_quartic(path, coord, radii):
    require(max(radii[:7]) < 255, "quartic grid width")
    with path.open("wb") as f:
        f.write(struct.pack("<III", 0x16430023, N+M, len(radii)))
        f.write(np.asarray(radii, dtype="<u2").tobytes())
        f.write(coord.astype("<u2", copy=False).tobytes())
    require(hashlib.sha256(path.read_bytes()).hexdigest() == QUARTIC_DIGEST,
            "quartic coordinate commitment")


def quartic_run(executable, path, cover):
    result = subprocess.run([str(executable), str(path), str(cover), str(cover)],
                            capture_output=True, text=True, check=True)
    matches = re.findall(r"^partition (\d+) states (\d+) comparisons (\d+) elapsed \d+$",
                         result.stdout, re.MULTILINE)
    expected = (cover, 1+2*(N+M)+2*(N+M)**2, QUARTIC_COUNTS[cover])
    require(len(matches) == 1 and tuple(map(int, matches[0])) == expected, "quartic counts")
    print(f"quartic cover {cover}: {expected[1]} states, {expected[2]} comparisons, 0 survivors",
          flush=True)


@contextmanager
def build_sextic(work, sdk):
    if sdk:
        require(sys.platform == "win32", "Lean SDK option requires Windows")
        cc = [str(sdk.resolve() / "bin/clang.exe"), f"--sysroot={sdk.resolve()}", "-fuse-ld=lld"]
    else:
        compiler = shutil.which("cc") or shutil.which("gcc") or shutil.which("clang")
        require(compiler is not None, "a GCC- or Clang-compatible C compiler is required")
        cc = [compiler]
    target = work / ("sextic.dll" if sys.platform == "win32" else "sextic.so")
    flags = ["-nostdlib", "-Wl,--entry,cross_entry"] if sdk else ["-fPIC"]
    subprocess.run([*cc, "-O3", "-std=c11", "-shared", *flags,
                    str(HERE / "strong23_relations.c"), "-o", str(target)], check=True)
    lib = ctypes.CDLL(str(target))
    call = lib.cross_scan
    call.argtypes = [ctypes.c_uint32]*9 + [ctypes.c_void_p]*18
    call.restype = None
    try:
        yield call
    finally:
        if sys.platform == "win32":
            from _ctypes import FreeLibrary
            FreeLibrary(lib._handle)


def words(n, k):
    return sum(2**i * math.comb(n, i) * math.comb(k, i) for i in range(min(n, k)+1))


def covers(radii):
    widths = [max((8*(r+2)-1).bit_length(), 11) for r in radii[:7]]
    axes = []
    for exp, radius in zip(widths, radii):
        width = 1 << exp
        half = [(2*i+1)*width//16 for i in range(4)]
        offsets = half + [width-1-s for s in reversed(half)]
        require(min((b-a) % width for a, b in zip(offsets, offsets[1:]+offsets[:1])) > radius,
                "cover spacing")
        axes.append(offsets)
    return [16-w for w in widths], list(zip(*axes))


def index_states(n, coord, first, second):
    # The generator reuses its buffer. Preserve each block before requesting the next.
    pairs = np.concatenate([block.copy() for block in pair_blocks(n)])
    require(bool(np.all(pairs[1:] > pairs[:-1])), "unique ordered pair labels")
    x, y = (pairs >> 16).astype(np.uint16), (pairs & 65535).astype(np.uint16)
    ext = np.arange(2*n+1, coord.shape[1], dtype=np.uint32)

    def index(v, w):
        keys = ((v.astype(np.uint32) >> (16-first)) << second) + (w.astype(np.uint32) >> (16-second))
        counts = np.bincount(keys, minlength=1 << (first+second))
        return np.r_[0, np.cumsum(counts)].astype(np.uint32), np.argsort(keys)

    starts, perm = index(coord[0,x]+coord[0,y], coord[1,x]+coord[1,y])
    ext_starts, ext_perm = index(coord[0,ext], coord[1,ext])
    require(int(starts[-1]) == words(n, 2) and int(ext_starts[-1]) == len(ext), "pair index")
    return starts, x[perm], y[perm], ext_starts, ext[ext_perm]


def scanner(call, n, coord, radii, bits, second, cap):
    first = bits[0]
    indices = index_states(n, coord, first, second)
    vectors = np.zeros((coord.shape[1], 8), dtype=np.uint16)
    vectors[:, :7] = coord[:7].T
    require(vectors.ctypes.data % 16 == 0, "vector alignment")
    bits32, radii32 = (np.asarray(v, dtype=np.uint32) for v in (bits, radii))
    hash_bits = max(2, cap.bit_length())
    remainder = sum(bits[1:])-second
    require(0 < remainder <= 32 and hash_bits < 32, "native hash width")
    heads = np.empty(1 << hash_bits, dtype=np.uint32)
    work = [np.empty(cap, dtype=np.uint32) for _ in range(5)]
    seen = np.empty(1 << max(0, remainder-6), dtype=np.uint64)
    stats = np.empty(3, dtype=np.uint64)

    def run(i, j, offset):
        offsets = np.array([*offset, 0], dtype=np.uint16)
        require(offsets.ctypes.data % 16 == 0, "offset alignment")
        heads.fill(0)
        seen.fill(0)
        args = (bits32, radii32, coord, vectors, offsets, *indices, heads, *work, seen, stats)
        call(n, coord.shape[1], coord.shape[0], i, j, first, second, cap, hash_bits,
             *(a.ctypes.data for a in args))
        require(int(stats[0]) <= cap, "subdivision capacity")
        return tuple(map(int, stats))

    return run


def validate_sextic(call):
    n, m = 6, 2
    states = [v for v in itertools.combinations_with_replacement(range(2*n+1), 3)
              if all(j+1 not in v for j in v if j % 2)]
    states += [(u, 0, v) for u in range(2*n+1) for v in range(2*n+1, 2*(n+m)+1)]
    bits = [2]*7
    half = [(2*i+1)*16384//16 for i in range(4)]
    cases = ("six inner", "four inner, one outer", "two inner, two outer",
             "exactly at radius", "one tick beyond radius")
    for k, case in enumerate(cases):
        coord = np.zeros((81, 2*(n+m)+1), dtype=np.uint16)
        g = coord[:, 1::2]
        g[:] = np.random.default_rng(831016+k).integers(0, GRID, g.shape)
        if k == 0:
            g[:,5] = g[:,0]+g[:,1]+g[:,2]-g[:,3]-g[:,4]
        elif k == 1:
            g[:,6] = g[:,0]+g[:,1]+g[:,2]-g[:,3]
        else:
            g[:,7] = g[:,6]+g[:,0]-g[:,1]
            if k >= 3:
                g[:,7] += 3
            if k == 4:
                g[-1,7] += 1
        coord[:, 2::2] = -g
        values = np.stack([coord[:,x]+coord[:,y]+coord[:,z] for x,y,z in states])
        near = np.ones((len(states),len(states)), dtype=bool)
        for v in values.T:
            diff = v[:, None] - v[None, :]
            near &= (diff <= 3) | (-diff <= 3)
        scan = scanner(call, n, coord, [3]*81, bits, 1, len(states))
        total_hits = 0
        for offset in half + [16383-s for s in reversed(half)]:
            cells = (values[:, :7]+offset) >> 14
            same = np.all(cells[:,None,:] == cells[None,:,:], axis=2)
            compare = int(np.triu(same, 1).sum())
            unresolved = int(np.triu(same & near, 1).sum())
            parts = (scan(i, j, [offset]*7) for i in range(4) for j in range(2))
            require(tuple(map(sum, zip(*parts))) == (len(states), compare, unresolved),
                    f"direct sextic counts: {case}")
            total_hits += unresolved
        require((total_hits > 0) == (k != 4), f"planted relation outcome: {case}")
    print(f"sextic controls: {len(states)} states, 5 cases x 8 direct pair counts matched", flush=True)


def sextic_run(call, coord, radii, selected):
    bits, offsets = covers(radii)
    first, second = bits[0], bits[1]
    states = words(N, 3) + 2*M*words(N, 1)
    require(states == 3135735255 and bits == [5]*7, "sextic grid dimensions")
    blocks = 1 << (first+second)
    cap = (6*states + 5*blocks-1)//(5*blocks) + 30000
    scan = scanner(call, N, coord, radii, bits, second, cap)
    for cover in selected:
        visited = checked = 0
        for i in range(1 << first):
            for j in range(1 << second):
                count, comparisons, survivors = scan(i, j, offsets[cover])
                require(survivors == 0, f"sextic survivor in cover {cover}, block {i},{j}")
                visited += count
                checked += comparisons
            if (i+1) % 8 == 0:
                print(f"sextic cover {cover}: {i+1}/{1 << first} first-axis strips",
                      flush=True)
        require(visited == states and checked == SEXTIC_COUNTS[cover], "sextic counts")
        print(f"sextic cover {cover}: {visited} states, {checked} comparisons, 0 survivors", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("controls", "inputs", "quartic", "sextic"))
    parser.add_argument("--cover", type=int, help="scan just this cover; omit to scan all required covers")
    parser.add_argument("--lean-toolchain", type=Path, help="optional Windows Lean SDK containing clang")
    parser.add_argument("--work-directory", type=Path, help="use an existing dedicated build directory")
    args = parser.parse_args()
    with (nullcontext(args.work_directory) if args.work_directory else TemporaryDirectory()) as temp:
        work = Path(temp)
        if args.mode == "controls":
            self_test(compile_checker(work, args.lean_toolchain), work)
            with build_sextic(work, args.lean_toolchain) as call:
                validate_sextic(call)
            return
        inputs = ordered_inputs()
        for mode in (("quartic", "sextic") if args.mode == "inputs" else (args.mode,)):
            coord, radii = coordinates(inputs, mode)
            path = work / "quartic.bin"
            if mode == "quartic":
                write_quartic(path, coord, radii)
            else:
                covers(radii)
                require(hashlib.sha256(coord.astype("<u2", copy=False).tobytes()).hexdigest()
                        == SEXTIC_DIGEST, "sextic signed coordinates")
            print(f"{mode}: 40407 boxes, rank 81, first seven radii {radii[:7]}", flush=True)
            if args.mode == "inputs":
                continue
            count = 5 if mode == "quartic" else 4
            selected = range(count) if args.cover is None else [args.cover]
            require(all(0 <= k < count for k in selected), "invalid cover")
            if mode == "quartic":
                exe = compile_checker(work, args.lean_toolchain)
                self_test(exe, work)
                for k in selected:
                    quartic_run(exe, path, k)
            else:
                with build_sextic(work, args.lean_toolchain) as call:
                    validate_sextic(call)
                    sextic_run(call, coord, radii, selected)


if __name__ == "__main__":
    main()
