"""Signed-prime detector deductions from explicit disjoint boxes, summed as fixed-point integers."""
import argparse
import hashlib
import json
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
from time import monotonic
from flint import arb,ctx

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SCALE=10**36
def A(q):return arb(q.numerator)/q.denominator
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def pretty(q):
    s=10**30;k=(q*s).__floor__()
    return f"{k//s}.{k%s:030d}"

def load(paths,d,top):
    boxes=[]
    hashes={}
    for label,m,path in zip(("chi","f"),(1,2),paths,strict=True):
        rec=json.loads(path.read_bytes(),parse_float=Decimal)
        assert (rec["discriminant"],rec["family"],rec["height"])==(-d,label,top)
        assert rec["winding"]==len(rec["positive_zeros"])
        r=F(rec["radius"]);assert 0<r<F(1,10**7)
        for z in rec["positive_zeros"]:
            c=F(z)
            if c+r<10000:continue
            assert 10000<c-r and c+r<top
            boxes.append((c,r,m))
        hashes[path.resolve().relative_to(ROOT).as_posix()]=sha(path)
    boxes.sort()
    assert all(a[0]+a[1]<b[0]-b[1] for a,b in zip(boxes,boxes[1:]))
    q=[]
    for c,r,m in boxes:
        hi=A(c+r);z=A(c)+arb(0,A(r).upper())
        q.append((z,m,(1/(4+hi**2)).lower()))
    return q,hashes

def run(d,top,paths,bands,cuts):
    assert 1<=min(cuts) and cuts==sorted(set(cuts)) and max(cuts)<=1000
    assert all(b in (19,20) for b in bands)
    ctx.prec=120
    boxes,hashes=load(paths,d,top)
    assert len(boxes)>max(cuts)
    print("certified box input",d,top,len(boxes),hashes,flush=True)
    totals=[[0]*len(bands) for c in cuts]
    count=[0]*len(cuts)
    half=[arb(b)/2 for b in bands]
    start=monotonic()
    for i,(a,ma,wa) in enumerate(boxes):
        prev=0
        for segment,stop in enumerate(cuts):
            for b,mb,wb in boxes[i+prev+1:i+stop+1]:
                gap=b-a
                assert gap>0
                # Both outer indices contribute, giving their two weights in one term.
                coeff=(ma*mb)*(wa+wb)*(arb(SCALE)/18)
                for j,h in enumerate(half):
                    t=gap*h
                    mag=abs(t.sin()).lower()
                    if mag>0:
                        lower=(coeff*(mag/t.upper())**2).lower()
                        tick=int(lower.floor().unique_fmpz())
                        assert tick>=0
                        totals[segment][j]+=tick
                count[segment]+=1
            prev=stop
        if (i+1)%30000==0:
            print("roots",i+1,"pairs",sum(count),"seconds",round(monotonic()-start),flush=True)
    for seg,n in enumerate(cuts):
        expected=n*len(boxes)-n*(n+1)//2
        assert expected==sum(count[:seg+1])
        gains={str(b):F(sum(v[j] for v in totals[:seg+1]),SCALE) for j,b in enumerate(bands)}
        suffix="-".join(map(str,bands))
        path=HERE/f"direct-{d}-h{top}-bands{suffix}-lag{n}.json"
        rec=dict(D=-d,height=10000,upper_cutoff=top,status="certified",successors=n,
                 root_count=len(boxes),pair_count=expected,arb_bits=ctx.prec,
                 per_pair_denominator=str(SCALE),gain_lower={b:str(v) for b,v in gains.items()},
                 decimal_lower={b:pretty(v) for b,v in gains.items()},root_tables_sha256=hashes,
                 verifier_sha256=sha(Path(__file__)))
        path.write_text(json.dumps(rec,indent=2)+"\n",encoding="ascii")
        print("PASS",path.name,expected,rec["decimal_lower"],flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("d",type=int,choices=[23,83]);p.add_argument("top",type=int,choices=[20000,40000])
    p.add_argument("chi",type=Path);p.add_argument("f",type=Path)
    p.add_argument("--bands",nargs="+",type=int,default=[19,20])
    p.add_argument("--cuts",nargs="+",type=int,default=[100])
    a=p.parse_args();assert __debug__
    run(a.d,a.top,[a.chi,a.f],a.bands,a.cuts)
