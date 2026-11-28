"""Refine pre-counted conductor 83 zeros by certifying endpoint signs at 650 decimals."""
import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def refine(work, family, cut):
    sys.path.insert(0,str(work/'race-three-lower'))
    import ultra
    ctx.prec=3000
    ultra.H=8500;ultra.WID=14;ultra.BASE=1<<18;ultra.FULL=1<<21
    ultra.W=1080;ultra.L=1940;ultra.STRIP=23
    ultra.phi=arb.pi()/2-arb(1)/20
    ultra.unit=acb(0,ultra.phi).exp()
    assert ultra.H*ultra.WID*2< ultra.BASE
    assert ultra.phi+arb(1)/ultra.STRIP < arb.pi()/2
    b=2*arb.pi()/arb(83).sqrt() if family=='f' else arb.pi()/83
    assert b*(ultra.phi+arb(1)/ultra.STRIP).cos()>0
    old_paths=[work/'race-three-lower'/f'roots83-{family}-2400-p450.json']
    if family=='f':
        old_paths.append(ROOT/'research-new-window/roots83-f-2400-5000-p450.json')
    else:
        old_paths.append(ROOT/'research-new-transfer/roots83-chi-5000-p450.json')
    old=json.loads(old_paths[0].read_text());extra=json.loads(old_paths[1].read_text())
    source_Q=10**450
    assert old['scale']==extra['scale']==source_Q and old['radius']==extra['radius']==1
    if family=='chi':
        assert extra['ticks'][:len(old['ticks'])]==old['ticks']
        ticks=extra['ticks']
    else:
        ticks=old['ticks']+extra['ticks']
    assert len(ticks)==(8035 if family=='chi' else 12555)
    assert all(a+2<b for a,b in zip(ticks,ticks[1:])) and all(abs(t-cut*source_Q)>1 for t in ticks)
    ticks=[v for v in ticks if v<cut*source_Q]
    start=time.monotonic()
    print('START',family,cut,len(ticks),'bits',ctx.prec,'source',[(p.name,digest(p)) for p in old_paths],flush=True)
    vals,k,trunc=ultra.weights(83,family)
    print('weights',family,'seconds',round(time.monotonic()-start,2),flush=True)
    vv,first,dt=ultra.fine(vals,k,cut);del vals
    W=ultra.W
    rem=arb(10)**6*(ultra.WID*k*dt)**W*math.factorial(W//2)**2/math.factorial(W)
    den=1-(-2*arb.pi()*ultra.H/ultra.STRIP).exp()
    alias=2*arb(10)**8*(-(2*arb.pi()*ultra.H-k*cut)/ultra.STRIP).exp()/den
    err=(trunc+rem+alias).upper()
    assert err<arb('1e-790')
    print('DFT',family,'error',err.str(14),'seconds',round(time.monotonic()-start,2),flush=True)
    e=arb(0,err)
    coeff=[(-1)**j*math.comb(W-1,j) for j in range(W)]
    Q=10**650;ratio=Q//source_Q;refined=[];left_signs=[];min_margin=None
    for oldtick in ticks:
        initial=arb(oldtick)/source_Q
        base=math.floor(float(initial/dt))-W//2+1
        fv=vv[base-first:base-first+W]
        assert len(fv)==W
        def calc(value,derivative=False):
            x=value/dt-base
            assert W//2-1<x<W//2
            ww=[c/(x-j) for j,c in enumerate(coeff)]
            den=sum(ww);answer=sum(y*w for y,w in zip(fv,ww))/den
            if derivative:
                slope=sum(w*(answer-y)/(x-j) for j,(y,w) in enumerate(zip(fv,ww)))/den/dt
                return answer,slope
            return answer+e
        val,slope=calc(initial,True)
        t=(initial-val/slope).mid()
        tick=int((t*Q+arb(1)/2).floor().unique_fmpz())
        left=calc(arb(tick-1)/Q);right=calc(arb(tick+1)/Q)
        assert left*right<0,(family,len(refined),left.str(12),right.str(12))
        assert abs(tick-ratio*oldtick)+1<=ratio
        m=min(abs(left).lower(),abs(right).lower())
        min_margin=m if min_margin is None else min(m,min_margin)
        refined.append(tick);left_signs.append(1 if left>0 else -1)
        if len(refined)%500==0:
            print('boxes',family,len(refined),len(ticks),'seconds',round(time.monotonic()-start,2),flush=True)
    assert len(refined)==len(ticks) and all(a==-b for a,b in zip(left_signs,left_signs[1:]))
    dst=HERE/f'roots83-{family}-{cut}-p650.json'
    dst.write_text(json.dumps(dict(scale=Q,radius=1,ticks=refined),separators=(',',':')),encoding='ascii')
    record=dict(D=-83,family=family,height=cut,count=len(ticks),digits=650,
        precision=ctx.prec,sampling=ultra.H,strip=ultra.STRIP,width=ultra.WID,
        local_interpolation=W,frequency_length=ultra.FULL,cutoff=ultra.L,
        alpha_deficit='1/20',left_signs_alternate=True,first_left_sign=left_signs[0],
        alias=alias.str(19),truncation=trunc.str(19),interpolation=rem.str(19),
        uniform_error=err.str(19),minimum_endpoint_abs=min_margin.str(19),
        source_sha256={p.name:digest(p) for p in old_paths},table_sha256=digest(dst),
        archive_engine_sha256=digest(Path(ultra.__file__)),verifier_sha256=digest(Path(__file__)),
        elapsed_seconds=round(time.monotonic()-start,2))
    (HERE/f'refine83-{family}-{cut}.json').write_text(json.dumps(record,indent=2),encoding='ascii')
    print('PASS',json.dumps(record),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Python assertions are required')
    cli=argparse.ArgumentParser()
    cli.add_argument('work',type=Path)
    cli.add_argument('family',choices=('chi','f'))
    cli.add_argument('--cut',type=int,choices=(1500,2400,5000),default=5000)
    ns=cli.parse_args();refine(ns.work.resolve(),ns.family,ns.cut)
