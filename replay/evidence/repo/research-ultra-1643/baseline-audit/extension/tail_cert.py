"""Create a grouped-tail certificate from a signed prime log and a direct-pair witness."""
import argparse
import hashlib
import json
import re
from fractions import Fraction as F
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    raw=p.read_bytes()
    return raw.decode("utf-16" if raw.startswith((b"\xff\xfe",b"\xfe\xff")) else "utf-8-sig")
def interval(s,label):
    m=re.search(re.escape(label)+r" \[([^ ]+) \+/- ([^\]]+)\]",s)
    assert m,label
    a,r=F(m[1]),F(m[2])
    return a-r,a+r
def decimal(q,places,up):
    s=10**places
    k=(q*s).__ceil__() if up else (q*s).__floor__()
    return f"{k//s}.{k%s:0{places}d}"
def detector(log,d,B):
    text=read(log).splitlines()
    [mass]=[s for s in text if s.startswith(f"d {d} tail mass ")]
    [result]=[s for s in text if s.startswith(f"{d} {B}.0 prime correction ")]
    mlo,mhi=interval(mass,"tail mass")
    assert interval(mass,"log-moment upper")[1]<F(6,5)*mlo
    gain=F(69,3200)*(F(64,65)*mlo-F(1,10**8))-F(70,1600)**2*mhi/8+mlo/1538
    gamma=sum(mult*(F(1,12*w*w)-F(1,12*(w+10)**2)-F(1,1000)/k) for mult,w,k in (
        (F(1,2),F(7,4),F(1,2)),(2,F(3,2),F(1))))
    assert min(gain,gamma)>0
    raw=interval(result,"high variance upper")[1]-F(2,18*B)*(F(5,2)*gain+gamma*mlo)
    return raw,[mass,result]

def emit(d,B,log,witness,dest):
    raw,evidence=detector(log,d,B)
    if witness.suffix==".json":
        r=json.loads(witness.read_bytes())
        assert r["D"]==-d and r["height"]==10000 and r["status"]=="certified"
        g=F(r["gain_lower"][str(B)])
        high=r["upper_cutoff"];count=r["pair_count"];root_hashes=r["root_tables_sha256"]
    else:
        txt=read(witness)
        m=re.search(rf"PASS D -{d} height (\d+) B {B} pairs (\d+) Fejer variance gain greater than ([0-9.]+)",txt)
        assert m
        high,count=int(m[1]),int(m[2]);g=F(m[3])
        root_hashes={k:v for k,v in re.findall(r"table (\S+) ([a-f0-9]{64})",txt)}
        assert len(root_hashes)==2
    assert 0<g<raw
    final=raw-g
    record={"D":-d,"height":10000,"status":"certified","bandwidth":B,"pair_upper_cutoff":high,
            "selected_pairs":count,"positive_pair_gain_lower":str(g),"prime_detector_upper":str(raw),
            "variance_upper":decimal(final,24,True),"exact_rational_upper":str(final),
            "root_tables_sha256":root_hashes,"signed_prime_evidence":evidence,
            "input_sha256":{p.resolve().relative_to(ROOT).as_posix():digest(p) for p in (log,witness,Path(__file__))}}
    if B==19 and witness.suffix!=".json":
        previous=json.loads((HERE.parent/"v2-difference.json").read_bytes())[str(d)]
        assert raw==F(previous["raw_audit"]) and g==F(previous["audit_gain"])
        assert F(record["variance_upper"])<F(previous["audit_variance"])
    dest.write_text(json.dumps(record,indent=2)+"\n",encoding="ascii")
    print("PASS original grouped variance",d,B,"strict upper",record["variance_upper"],
          "positive pairs",count,"exact prime detector",raw,flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("d",type=int,choices=[23,83])
    p.add_argument("B",type=int,choices=[19,20])
    p.add_argument("log",type=Path);p.add_argument("pairs",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args()
    assert a.out.resolve().parent==HERE
    emit(a.d,a.B,a.log,a.pairs,a.out)
