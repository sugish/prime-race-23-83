"""Check bounded relations in the two selected 4.09% witnesses (standard Python).

From the repository root, run python -I -B replay/selected_relations.py.
Given the refined zero enclosures through 5,000, this proves that no nonzero
combination of the heads with l1 norm at most 844, together with at most
two signed non-head ordinates through 5,000, vanishes after like terms are
canceled. This includes repetitions and the empty head or external part.
The higher external degrees, the -23 band above 5,000, and certification of
the zero boxes are separate inputs to the complete density comparison.

The compressed file holds the first (multiplier) coordinate of the 81 and 121
archived reduced dual-basis rows. Every claimed property of these candidate
integers is checked below. The published tick intervals, each of radius one
in its decimal scale, are the arithmetic inputs.
"""

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
DEGREE = 844
HEIGHT = 5000
# SHA-256 commitments to the refined tick inputs of the selected witnesses.
INPUTS = {
    23: (
        ("roots23-chi-5000-p450.json", 1, "7687aeb30b6605cb9b498f45c2fae5d43491b1ac0b8810a1b7814938a9e980b6"),
        ("roots23-f-2400-p450.json", 2, "b93683d14522dd09788641d97b3ef4009ae73044d56f5652c3afeb02e895e850"),
        ("roots23-f-2400-5000-p450.json", 2, "d36fd3f9bf0c3fab235a452f4c6b73e65e0645e49c0dd8b5d8dc836f766560bf"),
    ),
    83: (
        ("roots83-chi-5000-p650.json", 1, "388b6c6fdf86ecdda69587e907dc30580e1dcbb3b6b6768f6b7cf0e26da5b152"),
        ("roots83-f-5000-p650.json", 2, "075ee4796da118e2f2a49cb7162eb291f20b24bcc442b363fc1ad82ebd69a2c2"),
    ),
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def ordinates(disc, n, digits, archive):
    scale = 10**digits
    waves = []
    for name, mass, digest in INPUTS[disc]:
        member = name if disc == 23 else "repo/research-ultra-1643/arithmetic/" + name
        raw = archive.read(member)
        require(hashlib.sha256(raw).hexdigest() == digest, name)
        data = json.loads(raw)
        require(data["scale"] == scale and data["radius"] == 1, "tick scale")
        for t in data["ticks"]:
            require(1 < t < HEIGHT * scale - 1, "invalid zero box")
            waves.append((t, 4 // mass**2))
    ordered = sorted(t for t, _ in waves)
    require(all(y - x > 2 for x, y in itertools.pairwise(ordered)), "overlapping boxes")

    # Order the specified finite waves by inverse squared amplitude. The
    # disjoint simple-zero boxes above carry individual weights one or two.
    waves.sort(key=lambda item: item[1] * (scale**2 + 4 * item[0]**2))
    head, rest = waves[:n], waves[n:]
    inner = max(k * (scale**2 + 4 * (t + 1)**2) for t, k in head)
    outer = min(k * (scale**2 + 4 * (t - 1)**2) for t, k in rest)
    require(inner < outer, "head membership")
    return scale, [t for t, _ in head], [t for t, _ in rest]


def centered(x, scale):
    return (x + scale // 2) % scale - scale // 2


def full_rank(rows):
    # An invertible reduction modulo this prime is invertible over Q.
    p = 1_000_000_007
    m = [[x % p for x in row] for row in rows]
    require(len(m) == len(m[0]) and all(len(row) == len(m) for row in m), "rank dimensions")
    for j in range(len(m)):
        pivot = next((i for i in range(j, len(m)) if m[i][j]), None)
        require(pivot is not None, "singular relation filter")
        m[j], m[pivot] = m[pivot], m[j]
        inverse = pow(m[j][j], -1, p)
        for i in range(j + 1, len(m)):
            c = m[i][j] * inverse % p
            for k in range(j + 1, len(m)):
                m[i][k] = (m[i][k] - c * m[j][k]) % p


def filters(head, qs, scale):
    rows, candidates = [], []
    for q in qs:
        res = [centered(q * t, scale) for t in head]
        peak = max(map(abs, res))
        # At a head-only zero, the integer e=sum a_i*t_i has |e| <= DEGREE.
        # The row applied to (a,e) is 0 mod scale and has magnitude < scale.
        require(DEGREE * (peak + abs(q)) < scale, "homogeneous filter too wide")
        rows.append(res + [-q])
        # With two additional signed ticks the rounding error grows by two.
        candidates.append((DEGREE * peak + (DEGREE + 2) * abs(q), q))
    full_rank(rows)
    return sorted(candidates)


def exclude_external(rest, candidates, scale):
    # If sum a_i*gamma_i + gamma_x - gamma_y were zero, then
    # distance(q*(t_x-t_y), scale*Z) <= DEGREE*peak + (DEGREE+2)*|q|.
    # Include y=0, both signs, and y=-x to test a repeated ordinate.
    first = candidates[:3]
    bins = [scale // (width + 1) for width, _ in first]
    require(len(bins) == 3 and min(bins) >= 3, "insufficient filtering precision")
    others = [0] + rest + [-t for t in rest]
    grid = defaultdict(list)

    def cell(tick):
        return tuple((q * tick % scale) * n // scale for n, (_, q) in zip(bins, first))

    for tick in others:
        grid[cell(tick)].append(tick)

    @lru_cache(maxsize=120000)
    def residue(q, t):
        return q * t % scale

    for tick in rest:
        # Bin width scale/n exceeds the tolerance in each coordinate. A
        # possible partner is therefore in a neighboring bin, including wrap.
        around = [[(i + step) % n for step in (-1, 0, 1)] for i, n in zip(cell(tick), bins)]
        for key in itertools.product(*around):
            for other in grid.get(key, ()):
                if other == tick:
                    continue  # canceled external term; covered by full_rank
                for width, q in candidates:
                    delta = centered(residue(q, tick) - residue(q, other), scale)
                    if abs(delta) > width:
                        break
                else:
                    raise ValueError("unresolved signed external relation")


def main():
    with gzip.open(HERE / "selected_relations.json.gz", "rt", encoding="ascii") as f:
        qs = json.load(f)
    for d, n, digits, archive in [(23, 80, 450, "selected-finite-data.zip"), (83, 120, 650, "bulk-data.zip")]:
        with ZipFile(HERE / archive) as z:
            scale, head, rest = ordinates(d, n, digits, z)
        require(len(rest) == (18469 if d == 23 else 20470), "wrong finite population")
        candidates = filters(head, qs[str(d)], scale)
        exclude_external(rest, candidates, scale)
        print(f"D=-{d}: rank {n+1}; l1(head) <= {DEGREE}; all signed singles and pairs "
              f"of {len(rest)} other ordinates through {HEIGHT} excluded.", flush=True)


if __name__ == "__main__":
    main()
