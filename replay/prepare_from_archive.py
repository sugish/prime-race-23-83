"""Export the public inputs from the original four-percent.zip in a new directory."""
import argparse
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath, PureWindowsPath
import re
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ORIGINAL = "a10cb72128b5ae109b5cbb26871c47b22f7de3be8e03b9e1de91d92aa8c4cba3"
PORTABLE_SCRIPTS = {"audit_order.py", "one_projection.py", "projection_redteam.py"}
CAP = "repo/research-ultra-1643/height/final-T10000-L10000-v2.json"
LARGE = 1024 * 1024


def digest(data):
    return sha256(data).hexdigest()


def json_bytes(obj):
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode()


def normalize(name, data):
    if PurePosixPath(name).name in PORTABLE_SCRIPTS:
        # Each of these three files sits three directories below the replay root.
        pattern = rb"""Path\.home\(\)/("[^"\r\n]+"|'[^'\r\n]+')"""
        portable = b'(Path(__file__).resolve().parents[3] / "old-work")'
        data, changes = re.subn(pattern, portable, data)
        if changes != 1:
            raise ValueError(f"expected one home directory default in {name}")
    if name == CAP:
        old = json.loads(data)["variance_file"]
        path = PureWindowsPath(old)
        if not path.is_absolute():
            raise ValueError("expected one absolute provenance field")
        original_value = json.dumps(old).encode("ascii")
        if data.count(original_value) != 1:
            raise ValueError("ambiguous provenance field")
        data = data.replace(original_value, json.dumps(path.name).encode("ascii"))
    return data


def export(archive, destination):
    if digest(archive.read_bytes()) != ORIGINAL:
        raise ValueError("source archive differs from the recorded original")
    with ZipFile(archive) as z:
        original = {name: z.read(name) for name in z.namelist()}
    original_manifest_bytes = original.pop("manifest.json")
    old_manifest = json.loads(original_manifest_bytes)
    if {k: digest(v) for k, v in original.items()} != old_manifest:
        raise ValueError("source member hashes differ")
    # Propagate only hash references to changed files. Numeric bounds keep their bytes.
    clean = {name: normalize(name, data) for name, data in original.items()}
    public = clean.copy()
    for _ in range(len(public) + 1):
        changes = {old_manifest[k].encode(): digest(public[k]).encode() for k in public
                   if old_manifest[k] != digest(public[k])}
        updated = {}
        for name, data in clean.items():
            if name.endswith(".json"):
                for before, after in changes.items():
                    data = data.replace(before, after)
            updated[name] = data
        if updated == public:
            break
        public = updated
    else:
        raise ValueError("cyclic hash references")

    destination.mkdir(parents=True, exist_ok=True)
    evidence = destination / "evidence"
    evidence.mkdir(exist_ok=False)
    manifest = {name: digest(data) for name, data in public.items()}
    heavy = []
    with ZipFile(destination / "bulk-data.zip", "x") as z:
        for name, data in sorted(public.items()):
            if len(data) >= LARGE:
                heavy.append(name)
                z.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED, compresslevel=6)
            else:
                target = evidence / name
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(data)
    (evidence / "manifest.json").write_bytes(json_bytes(manifest))
    info = dict(
        source_archive_name="four-percent.zip", source_archive_sha256=ORIGINAL,
        source_manifest_sha256=digest(original_manifest_bytes),
        public_manifest_sha256=digest((evidence / "manifest.json").read_bytes()),
        bulk_sha256=digest((destination / "bulk-data.zip").read_bytes()),
        bulk_members=heavy,
        members={name: {"source": old_manifest[name], "public": manifest[name]}
                 for name in sorted(public)},
    )
    (destination / "origin.json").write_bytes(json_bytes(info))
    print("public_manifest_sha256", info["public_manifest_sha256"])
    print("bulk_sha256", info["bulk_sha256"])
    print("public_members", len(public), "bulk_members", len(heavy))
    print("changed", [name for name in public if public[name] != original[name]])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("destination", type=Path)
    args = cli.parse_args()
    export(args.archive, args.destination)
