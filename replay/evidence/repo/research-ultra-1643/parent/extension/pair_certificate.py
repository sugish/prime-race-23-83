"""Certify positive Fejer pairs by binned first moments and a uniform Taylor remainder."""
import argparse
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from flint import arb,ctx
import numpy as np

Q=10**12
RADIUS=5001
WEIGHT=10**17
GRID=4096
SUB=8192
LIMIT=2**63-1


def read_rows(d,top,source):
    rows=[]
    files={}
    for name,m in (("chi",1),("f",2)):
        p=source/f"certified{d}-{name}-{top}.json"
        raw=p.read_bytes()
        rec=json.loads(raw,parse_float=Decimal)
        assert rec["discriminant"]==-d and rec["family"]==name and rec["height"]==top
        assert rec["winding"]==len(rec["positive_zeros"])
        assert F(rec["radius"])+F("2e-13")<F(RADIUS-1,Q)
        for root in rec["positive_zeros"]:
            tick=int(root*Q)
            if tick+RADIUS<10000*Q:
                continue
            assert 10000*Q<tick-RADIUS<tick+RADIUS<top*Q
            w=(WEIGHT*Q**2)//(4*Q**2+(tick+RADIUS)**2)
            rows.append((tick,m,w))
        files[p.name]=sha256(raw).hexdigest()
    rows.sort()
    ts,ms,ws=np.array(rows,dtype=np.int64).T
    assert np.min(np.diff(ts))>2*RADIUS
    return ts,ms,ws,files


def certificate(d,top,source,neighbors,bands):
    ctx.prec=115
    ts,ms,ws,sources=read_rows(d,top,source)
    assert 0<neighbors<len(ts)
    max_delta=int(np.max(ts[neighbors:]-ts[:-neighbors]))
    assert max_delta*GRID<LIMIT and Q*SUB<LIMIT
    cells=max_delta*GRID//Q+1
    counts=np.zeros(cells,dtype=np.int64)
    weights=np.zeros_like(counts)
    slopes=np.zeros_like(counts)
    max_factor=8*int(max(ws))
    for lag in range(1,neighbors+1):
        delta=ts[lag:]-ts[:-lag]
        cell,rem=np.divmod(delta*GRID,Q)
        u=(rem*SUB)//Q-SUB//2
        counts+=np.bincount(cell,minlength=cells)
        assert int(counts.max())*max_factor*(SUB//2)<LIMIT
        factor=ms[lag:]*ms[:-lag]*(ws[lag:]+ws[:-lag])
        np.add.at(weights,cell,factor)
        np.add.at(slopes,cell,factor*u)
    count=int(counts.sum())
    assert count==neighbors*len(ts)-neighbors*(neighbors+1)//2
    assert all(np.abs(slopes)<=weights*(SUB//2))
    eps=arb(1)/(GRID*SUB)+arb(2*RADIUS)/Q
    span=arb(1)/(2*GRID)+arb(2*RADIUS)/Q
    occupied=np.flatnonzero(counts)
    gains={}
    for band in bands:
        total=arb(0)
        error=band*eps/3+band**2*span**2/12
        for j in occupied:
            x=arb(2*int(j)+1)/(2*GRID)
            z=band*x/2
            sinc=z.sin()/z
            derivative=band*sinc*(z.cos()-sinc)/z
            bound=(sinc*sinc-error)*int(weights[j])+derivative*int(slopes[j])/(GRID*SUB)
            if bound>0:
                total+=bound.lower()
        rounded=(total*10**18/(18*WEIGHT)).lower().floor().unique_fmpz()
        gains[str(band)]=f"{int(rounded)//10**18}.{int(rounded)%10**18:018d}"
    return dict(status="certified",D=-d,range=[10000,top],source_sha256=sources,successors=neighbors,
                roots=len(ts),pairs=count,bins=len(occupied),grid=GRID,subdivisions=SUB,radius_ticks=RADIUS,
                variance_gain_lower=gains,verifier_sha256=sha256(Path(__file__).read_bytes()).hexdigest())


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("d",type=int,choices=(23,83))
    cli.add_argument("top",type=int)
    cli.add_argument("source",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--neighbors",type=int,default=100)
    cli.add_argument("--bands",nargs="+",type=int,default=[19,20])
    a=cli.parse_args()
    assert __debug__ and 1<=min(a.bands)<=max(a.bands)<=25
    rec=certificate(a.d,a.top,a.source,a.neighbors,sorted(set(a.bands)))
    payload=json.dumps(rec,indent=2)+"\n"
    if a.output.exists():
        assert a.output.read_text("ascii")==payload
    else:
        with a.output.open("x",encoding="ascii",newline="\n") as stream:
            stream.write(payload)
    print(rec["D"],rec["pairs"],rec["variance_gain_lower"])
