"""Compose two signed prime detectors and two nonnegative-pair certificates."""
import argparse
from fractions import Fraction as F
import json
import re
from pathlib import Path
from aggregate import ROOT, HERE, digest, text_file, decimal_value


def ball(line, label):
    m=re.search(re.escape(label)+r" \[([^ ]+) \+/- ([^\]]+)\]",line)
    assert m, (line,label)
    mid,rad=F(m[1]),F(m[2])
    return mid-rad,mid+rad


def detector(path, d, band):
    lines=text_file(path).splitlines()
    [mass_line]=[x for x in lines if x.startswith(f"d {d} tail mass ")]
    [result_line]=[x for x in lines if x.startswith(f"{d} {band}.0 prime correction ")]
    lo,hi=ball(mass_line,"tail mass")
    assert ball(mass_line,"log-moment upper")[1] < F(6,5)*lo
    initial=ball(result_line,"high variance upper")[1]
    gain=F(69,3200)*(F(64,65)*lo-F(1,10**8))-F(70,1600)**2*hi/8+lo/1538
    gamma=sum(m*(F(1,12)/w**2-F(1,12)/(w+10)**2-F(10,10000)/k)
              for m,w,k in ((F(1,2),F(7,4),F(1,2)),(2,F(3,2),1)))
    assert min(gain,gamma)>0
    return initial-F(2,18*band)*(F(5,2)*gain+gamma*lo),ball(result_line,"prime correction"),[mass_line,result_line]


def run(d, band, first, second, independent, production, destination):
    ds=[detector(log,d,band) for log in (first,second)]
    assert max(t[1][0] for t in ds) <= min(t[1][1] for t in ds)
    raw=max(t[0] for t in ds)
    a=json.loads(independent.read_bytes())
    b=json.loads(production.read_bytes())
    assert a["D"]==b["D"]==-d and a["height"]==b["interval"][0]==10000
    assert a["upper_cutoff"]==b["interval"][1]
    assert a["source_hashes"]==b["source_sha256"]
    deps={p.relative_to(ROOT).as_posix():digest(p) for p in (independent,production,HERE/"variance.py",HERE/"fejer_check.py")}
    for key,value in a["source_hashes"].items():
        assert digest(HERE/key)==value
        deps[(HERE/key).relative_to(ROOT).as_posix()]=value
    gain=min(F(a["positive_kernel_gain_lower"][str(band)]),F(b["variance_gain_lower"][str(band)]))
    value=raw-gain
    assert value>0
    ceiling=-((-value.numerator*10**15)//value.denominator)
    record=dict(D=-d,height=10000,status="certified",variance_upper=decimal_value(F(ceiling,10**15)),
                bandwidth=band,positive_pair_gain_lower=decimal_value(gain),
                prime_detector_upper=str(raw),detector_evidence=[dict(path=log.relative_to(ROOT).as_posix(),
                        records=result[2]) for log,result in zip((first,second),ds)],
                dependencies_sha256=deps)
    for log,result in zip((first,second),ds):
        assert all(line in text_file(log).splitlines() for line in result[2])
    contents=json.dumps(record,indent=2)+"\n"
    out=HERE/destination
    if out.exists():
        assert out.read_text(encoding="ascii")==contents
    else:
        with out.open("x",encoding="ascii",newline="\n") as stream:stream.write(contents)
    print(out.name,record["variance_upper"],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("d",type=int,choices=(23,83))
    parser.add_argument("band",type=int)
    for name in ("first","second","independent","production"):
        parser.add_argument(name,type=lambda x:(ROOT/x).resolve())
    parser.add_argument("destination")
    a=parser.parse_args()
    assert __debug__
    run(a.d,a.band,a.first,a.second,a.independent,a.production,a.destination)
