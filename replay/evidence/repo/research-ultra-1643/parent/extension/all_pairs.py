"""Bound all distinct positive-height Fejer pairs using near-bin Taylor means and remote phase sums."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from flint import arb,ctx
import numpy as np

from pair_certificate import Q,RADIUS,WEIGHT,GRID,SUB,LIMIT,read_rows

PHASE=10**8
UNIT=10**21


def near(ts,ms,ws,lagmax,bands):
    cells=int(np.max(ts[lagmax:]-ts[:-lagmax]))*GRID//Q+1
    counts=np.zeros(cells,dtype=np.int64)
    weights=np.zeros_like(counts)
    slopes=np.zeros_like(counts)
    maxfactor=8*int(ws.max())
    assert cells*Q<LIMIT and Q*SUB<LIMIT
    for lag in range(1,lagmax+1):
        delta=ts[lag:]-ts[:-lag]
        cell,rem=np.divmod(delta*GRID,Q)
        phase=(rem*SUB)//Q-SUB//2
        counts+=np.bincount(cell,minlength=cells)
        assert int(counts.max())*maxfactor*(SUB//2)<LIMIT
        f=ms[lag:]*ms[:-lag]*(ws[lag:]+ws[:-lag])
        np.add.at(weights,cell,f)
        np.add.at(slopes,cell,f*phase)
    eps=arb(1)/(GRID*SUB)+arb(2*RADIUS)/Q
    span=arb(1)/(2*GRID)+arb(2*RADIUS)/Q
    result={}
    for b in bands:
        total=arb(0)
        for j in np.flatnonzero(counts):
            x=arb(2*int(j)+1)/(2*GRID)
            low=x-span
            first=arb(b)/3
            second=arb(b*b)/6
            if low>0:
                local_first=2/(b*low**2)+8/(b**2*low**3)
                local_second=2/low**2+8/(b*low**3)+24/(b**2*low**4)
                if local_first<first: first=local_first
                if local_second<second: second=local_second
            z=b*x/2
            sinc=z.sin()/z
            derivative=b*sinc*(z.cos()-sinc)/z
            error=first*eps+second*span**2/2
            term=int(weights[j])*(sinc*sinc-error)+int(slopes[j])*derivative/(GRID*SUB)
            if term>0:total+=term.lower()
        result[b]=int((total*UNIT/(18*WEIGHT)).lower().floor().unique_fmpz())
    return int(counts.sum()),result


def phases(ts,band):
    cosines=[]
    sines=[]
    for t in ts:
        z=arb(band*int(t))/Q
        for value,destination in ((z.cos(),cosines),(z.sin(),sines)):
            k=int((PHASE*value+arb(1)/2).floor().unique_fmpz())
            assert abs(PHASE*value-k)<1
            destination.append(k)
    return cosines,sines


def remote(ts,ms,ws,lagmax,band):
    c,s=phases(ts,band)
    err=1+(PHASE*band*RADIUS+Q-1)//Q
    constant=PHASE**2-4*err*PHASE-2*err**2
    m=list(map(int,ms))
    w=list(map(int,ws))
    M,MW,MC,MS,MWC,MWS=([0] for _ in range(6))
    for mj,wj,cj,sj in zip(m,w,c,s):
        a=mj*wj
        M.append(M[-1]+mj);MW.append(MW[-1]+a)
        MC.append(MC[-1]+mj*cj);MS.append(MS[-1]+mj*sj)
        MWC.append(MWC[-1]+a*cj);MWS.append(MWS[-1]+a*sj)
    n=len(ts)
    start=np.minimum(np.arange(n,dtype=np.int64)+lagmax+1,n)
    reach=Q
    count=0
    total=0
    bins=0
    while np.any(start<n):
        end=np.maximum(start,np.searchsorted(ts,ts+reach,side="right"))
        count+=int(np.sum(end-start))
        numerator=0
        for k in np.flatnonzero(end!=start):
            i=int(k);lo=int(start[i]);hi=int(end[i])
            base=constant*(w[i]*(M[hi]-M[lo])+MW[hi]-MW[lo])
            cos=c[i]*(w[i]*(MC[hi]-MC[lo])+MWC[hi]-MWC[lo])
            sin=s[i]*(w[i]*(MS[hi]-MS[lo])+MWS[hi]-MWS[lo])
            numerator+=m[i]*max(0,base-cos-sin)
        # (1-cos) is nonnegative and every selected physical distance is
        # bounded by (reach+2*RADIUS)/Q. Each shell is rounded downward.
        total+=2*UNIT*Q**2*numerator//(18*WEIGHT*PHASE**2*band**2*(reach+2*RADIUS)**2)
        start=end
        bins+=1
        reach=(reach*9+7)//8
    return count,total,bins


def run(d,top,folder,out,lagmax,bands):
    ctx.prec=105
    ts,ms,ws,src=read_rows(d,top,folder)
    cn,gn=near(ts,ms,ws,lagmax,bands)
    assert cn==len(ts)*lagmax-lagmax*(lagmax+1)//2
    sol={}
    for b in bands:
        cf,gf,shells=remote(ts,ms,ws,lagmax,b)
        assert cf+cn==len(ts)*(len(ts)-1)//2
        sol[str(b)]=dict(near=str(Fraction(gn[b],UNIT)),far=str(Fraction(gf,UNIT)),
                         total=str(Fraction(gn[b]+gf,UNIT)),shells=shells)
        print(d,top,b,sol[str(b)]["total"],flush=True)
    solution=dict(D=-d,status="certified",cutoff=top,height=10000,positive_zeros=len(ts),
                  pairs=cn+cf,near_pairs=cn,largest_near_lag=lagmax,source_sha256=src,totals=sol,
                  sources_sha256={p.name:sha256(p.read_bytes()).hexdigest()
                                  for p in (Path(__file__),Path(__file__).with_name("pair_certificate.py"))})
    payload=json.dumps(solution,indent=2)+"\n"
    if out.exists():
        assert out.read_text("ascii")==payload
    else:
        with out.open("x",encoding="ascii",newline="\n") as stream:stream.write(payload)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("d",type=int,choices=(23,83));p.add_argument("top",type=int)
    p.add_argument("source",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--lags",type=int,default=300);p.add_argument("--bands",type=int,nargs="+",default=[19,20])
    a=p.parse_args()
    assert __debug__ and 0<a.lags and all(0<b<=25 for b in a.bands)
    run(a.d,a.top,a.source.resolve(),a.output,a.lags,sorted(set(a.bands)))
