"""Reproduce the four-percent comparison from a self-contained input directory."""
import argparse
import importlib.util
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import file_digest
from io import StringIO
import json
import os
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent


def calculate(repo, old_work, sparse=False):
    program = repo / "research-next/audit-method/audit_order.py"
    sys.path.insert(0, str(program.parent))
    sys.argv = [str(program), "--work", str(old_work), *(["--sparse"] if sparse else [])]
    with redirect_stdout(StringIO()) as output:
        runpy.run_path(str(program), run_name="__main__")
    report = json.loads(output.getvalue())
    upper, lower = map(Fraction, (report["upper23"], report["lower83"]))
    if not upper < Fraction(1, 25) < lower or 100*(lower-upper) != Fraction(report["gap_percentage_points"]):
        raise ValueError("strict separation or percentage conversion failed")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sparse", action="store_true", help="recompute the lower projection using interval arithmetic")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O")
    manifest = json.loads((HERE / "manifest.json").read_bytes())
    for name, digest in manifest.items():
        with (HERE / name).open("rb") as stream:
            if file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"hash mismatch: {name}")
    # The extracted calculation may read only the bundle and the Python installation.
    allowed = [HERE, Path(sys.base_prefix).resolve(), Path(sys.prefix).resolve()]
    if args.sparse:
        for name in ("flint", "numpy", "scipy", "sympy", "mpmath"):
            spec = importlib.util.find_spec(name)
            if spec is not None and spec.submodule_search_locations:
                allowed.extend(Path(p).resolve() for p in spec.submodule_search_locations)
    def guard(event, arguments):
        if event == "open" and arguments and isinstance(arguments[0], (str, bytes, os.PathLike)):
            path = Path(os.fsdecode(arguments[0])).resolve()
            if not any(path.is_relative_to(root) for root in allowed):
                raise PermissionError(f"access outside the short proof bundle: {path}")
    sys.addaudithook(guard)
    result = calculate(HERE / "repo", HERE / "old-work", sparse=args.sparse)
    saved = "sparse-result.json" if args.sparse else "result.json"
    if result != json.loads((HERE / saved).read_bytes()):
        raise ValueError("recomputed comparison differs from saved result")
    print(json.dumps(result, indent=2))
