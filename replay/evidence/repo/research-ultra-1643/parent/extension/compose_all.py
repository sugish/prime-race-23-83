"""Combine two signed prime sums and two coverings of all positive Fejer pairs."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from aggregate import ROOT, decimal_value, digest
from variance import detector


def build(d, band, first, second, pair_file, other_file, destination):
    def read(p):
        return json.loads(p.read_bytes())

    dependencies = {}
    def pin(p, expected=None):
        key = p.relative_to(ROOT).as_posix()
        actual = digest(p)
        if expected is not None:
            assert actual == expected, (key, expected, actual)
        dependencies[key] = actual

    sols = [detector(p,d,band) for p in (first,second)]
    assert max(s[1][0] for s in sols) <= min(s[1][1] for s in sols)
    a, b = read(pair_file), read(other_file)
    assert a["status"] == b["status"] == "certified" and a["D"] == b["D"] == -d
    assert a["height"] == b["height"] == 10000 and b["bandwidth"] == band
    assert a["cutoff"] == b["pair_upper_cutoff"] and a["pairs"] == b["selected_pairs"]
    assert a["pairs"] == a["positive_zeros"]*(a["positive_zeros"]-1)//2
    assert a["source_sha256"] == {Path(k).name:v for k,v in b["root_tables_sha256"].items()}
    assert F(b["prime_detector_upper"]) == sols[1][0]
    for p in (Path(__file__), HERE.parent/"variance.py", first, second, pair_file, other_file):
        pin(p)
    for name, expected in a["sources_sha256"].items():
        pin(HERE/name, expected)
    for key in ("root_tables_sha256","input_sha256"):
        for name, expected in b[key].items():
            pin(ROOT/name, expected)
    baseline = other_file.parent
    second_pairs = next(ROOT/k for k in b["input_sha256"] if Path(k).name.startswith("all-pairs-"))
    other_pairs = read(second_pairs)
    assert other_pairs["upper_cutoff"] == a["cutoff"] and other_pairs["pair_count"] == a["pairs"]
    assert other_pairs["root_count"] == a["positive_zeros"]
    assert F(other_pairs["gain_lower"][str(band)]) == F(b["positive_pair_gain_lower"])
    for field in ("verifier_sha256","distant_verifier_sha256","direct_witness_sha256"):
        target = other_pairs[field]
        candidates = list(baseline.glob("*.py")) + list(baseline.glob(f"direct-{d}-h{a['cutoff']}-*.json"))
        hit = next(q for q in candidates if digest(q) == target)
        pin(hit, target)
    raw = max(s[0] for s in sols)
    gain = min(F(a["totals"][str(band)]["total"]), F(b["positive_pair_gain_lower"]))
    exact = raw-gain
    ceiling = F(-((-exact.numerator*10**18)//exact.denominator),10**18)
    assert 0 < exact <= ceiling and ceiling >= F(b["exact_rational_upper"])
    result = dict(D=-d,height=10000,status="certified",variance_upper=decimal_value(ceiling),
                  bandwidth=band,pair_upper_cutoff=a["cutoff"],selected_pairs=a["pairs"],
                  positive_pair_gain_lower=decimal_value(gain),prime_detector_upper=str(raw),
                  detector_evidence=[dict(path=p.relative_to(ROOT).as_posix(),records=s[2])
                                     for p,s in zip((first,second),sols)],
                  dependencies_sha256=dict(sorted(dependencies.items())))
    data = json.dumps(result,indent=2)+"\n"
    if destination.exists():
        assert destination.read_text("ascii")==data
    else:
        with destination.open("x",encoding="ascii",newline="\n") as f:
            f.write(data)
    print(destination.name,result["variance_upper"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("d",type=int,choices=(23,83))
    p.add_argument("band",type=int)
    for name in ("first","second","pair_file","other_file","destination"):
        p.add_argument(name,type=lambda s:Path(s).resolve())
    a=p.parse_args()
    assert __debug__
    build(**vars(a))
