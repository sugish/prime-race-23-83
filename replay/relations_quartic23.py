"""Rebuild the direct eight-grid quartic relation check for D=-23 through 5000.

Run python -I -B replay/relations_quartic23.py from the repository root.
See relations_quartic23.md for the bound proved and the grid argument.
"""

import argparse
from array import array
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
import random
import shutil
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))  # Also works with Python's isolated mode.
from selected_relations import DEGREE, filters, ordinates, require


SCALE = 65536
N_EXTERNAL = 18469
N_STATES = 1 + 2 * N_EXTERNAL + 2 * N_EXTERNAL**2
COORD_SHA256 = "9847c9386f27bb9706a3909c550695f9788e3bc8fe414fba5f7a5125e8664522"
C_SHA256 = "78d523ef590d634f0c9b6027cb85ef6f53ab2b94bcd538a43cf807afc8658edb"
HISTORICAL = (6768895, 6774201, 6773110, 6771974, 6775997)


def write_coordinates(path):
    with ZipFile(HERE / "selected-finite-data.zip") as archive:
        modulus, head, rest = ordinates(23, 80, 450, archive)
    require(DEGREE == 844 and len(rest) == N_EXTERNAL, "unexpected degree or population")
    with gzip.open(HERE / "selected_relations.json.gz", "rt", encoding="ascii") as f:
        multipliers = json.load(f)["23"]
    # The shared filter calculation certifies the homogeneous rank. Its widths
    # include two external zero-box errors. Include the remaining two here.
    rows = sorted((width + 2 * abs(q), q)
                  for width, q in filters(head, multipliers, modulus))
    require(len(rows) == 81 and all(2 * width < modulus for width, _ in rows),
            "unexpected four-term filters")
    radii = [width * SCALE // modulus + 5 for width, _ in rows]
    require(max(radii[:7]) < 255 and max(radii) < SCALE // 2, "grid radius")
    # The historical binary layout and C parser expect little-endian uint16/32.
    require(sys.byteorder == "little" and array("H").itemsize == 2, "little-endian host required")
    with path.open("wb") as output:
        output.write(struct.pack("<III", 0x16430023, len(rest), len(rows)))
        array("H", radii).tofile(output)
        for _, q in rows:
            coordinates = array("H", [0])
            for t in rest:
                value = ((q * t) % modulus) * SCALE // modulus
                coordinates.extend((value, -value % SCALE))
            coordinates.tofile(output)
    require(hashlib.sha256(path.read_bytes()).hexdigest() == COORD_SHA256,
            "coordinates differ from the archived D=-23 witness")


def compile_checker(directory, lean_toolchain):
    source = HERE / "relations_quartic23.c"
    require(hashlib.sha256(source.read_bytes()).hexdigest() == C_SHA256,
            "archived checker source changed")
    executable = directory / ("quartic.exe" if sys.platform == "win32" else "quartic")
    if lean_toolchain is not None:
        require(sys.platform == "win32", "--lean-toolchain uses the Windows x86-64 Lean SDK")
        sdk = lean_toolchain.resolve()
        compiler = [str(sdk / "bin" / "clang.exe"), "-DMINIMAL_MINGW_CRT",
                    f"--sysroot={sdk}", "-fuse-ld=lld"]
    else:
        cc = shutil.which("cc") or shutil.which("gcc") or shutil.which("clang")
        require(cc is not None, "install a C11 compiler or specify --lean-toolchain")
        compiler = [cc]
    subprocess.run([*compiler, "-O3", "-std=c11", str(source), "-o", str(executable)], check=True)
    return executable


def check_shift(executable, coordinates, shift):
    result = subprocess.run([str(executable), str(coordinates), str(shift), str(shift)],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(result.stdout, end="", flush=True)
    result.check_returncode()
    match = re.fullmatch(r"partition (\d+) states (\d+) comparisons (\d+) elapsed \d+\s*",
                         result.stdout)
    require(match is not None, "unexpected checker output")
    partition, count, comparisons = map(int, match.groups())
    require(partition == shift and count == N_STATES, "incomplete state set")
    if shift < len(HISTORICAL):
        require(comparisons == HISTORICAL[shift], "comparison count differs from archival run")
    return comparisons


def self_test(executable, directory):
    """Compare small-grid counts with direct enumeration, then plant a quartic relation."""
    n = 20
    rng = random.Random(1643)
    base = [rng.randrange(32) * 2048 for _ in range(n)]
    rows = [[(b + rng.randrange(40)) % SCALE for b in base] for _ in range(7)]
    rows += [[rng.randrange(SCALE) for _ in range(n)] for _ in range(5)]
    path = directory / "control.bin"

    def write_control():
        signed = [[0] + [v for x in row for v in (x, -x % SCALE)] for row in rows]
        with path.open("wb") as f:
            f.write(struct.pack("<III", 0x16430023, n, len(rows)))
            f.write(struct.pack("<" + "H" * len(rows), *([213] * len(rows))))
            for row in signed:
                f.write(struct.pack("<" + "H" * len(row), *row))
        return signed

    signed = write_control()
    pairs = [(a, b) for a in range(2*n + 1) for b in range(a, 2*n + 1)
             if not (a % 2 and b == a + 1)]
    result = subprocess.check_output([str(executable), str(path), "0", "7"], text=True)
    for shift in range(8):
        counts = Counter(tuple(((r[a] + r[b] + 256*shift) % SCALE) // 2048
                               for r in signed[:7]) for a, b in pairs)
        expected = sum(c * (c - 1) // 2 for c in counts.values())
        marker = f"partition {shift} states {len(pairs)} comparisons {expected} elapsed "
        require(expected > 0 and marker in result, "small direct comparison count")

    # The first four positive labels form the two states e1+e2 and e3+e4.
    # In row j their coordinates straddle a boundary for shift j, while
    # their cyclic distance is 2. Shift 7 must recover the planted collision.
    for j, row in enumerate(rows):
        if j < 7:
            edge = -256*j - 1
            row[1] = (edge - row[0]) % SCALE
            row[3] = (edge + 2 - row[2]) % SCALE
        else:
            row[3] = (row[0] + row[1] - row[2]) % SCALE
    write_control()
    bad = subprocess.run([str(executable), str(path), "7", "7"], capture_output=True, text=True)
    require(bad.returncode == 3 and "unresolved" in bad.stdout, "missed planted quartic collision")
    print("Small control: eight direct counts match; planted quartic boundary collision detected.",
          flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, choices=range(1, 9), default=1,
                        help="number of independent shift processes (default 1)")
    parser.add_argument("--lean-toolchain", type=Path,
                        help="Windows x86-64 Lean installation with bundled clang")
    parser.add_argument("--self-test", action="store_true",
                        help="run just the small native checker controls")
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        directory = Path(work)
        executable = compile_checker(directory, args.lean_toolchain)
        self_test(executable, directory)
        if args.self_test:
            return
        coordinates = directory / "coordinates.bin"
        write_coordinates(coordinates)
        print(f"Rebuilt degree-{DEGREE} coordinate file, SHA-256 {COORD_SHA256}", flush=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            runs = [pool.submit(check_shift, executable, coordinates, k) for k in range(8)]
            comparisons = [run.result() for run in runs]
    print(f"Eight direct shifts, {N_STATES:,} states each, "
          f"{sum(comparisons):,} candidate comparisons, zero unresolved.")


if __name__ == "__main__":
    main()
