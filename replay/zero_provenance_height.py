"""Certified zero boxes and argument-principle counts up to height 10,000."""
from pathlib import Path
from math import ceil, comb, factorial, floor, isqrt
import json
import sys
import time

import numpy as np
from flint import acb, acb_poly, arb, ctx

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
T=10000
H=10000
WIDTH=15
STRIP=320
SIZE=2**20
ORDER=176
SUB=32
ctx.prec=300
PHI=arb.pi()/2-arb(1)/160
ROT=acb(0,PHI).exp()


def theta_coefficients(d,limit):
    forms=(1,2 if d==23 else 3)
    coeff=[0]*(limit+1)
    for a,sign in zip(forms,(1,-1)):
        for y in range(-isqrt(4*a*limit//d),isqrt(4*a*limit//d)+1):
            u=isqrt(4*a*limit-d*y*y)
            for z in range(-u+(y+u)%(2*a),u+1,2*a):
                coeff[(z*z+d*y*y)//(4*a)]+=sign
    assert all(v%2==0 for v in coeff)
    return [v//2 for v in coeff]


def setup(q,name):
    b=2*arb.pi()/arb(q).sqrt() if name=='f' else arb.pi()/q
    a=arb(1)/2 if name=='f' else arb(3)/4
    k=arb(1) if name=='f' else arb(1)/2
    beta=b*(PHI+arb(1)/STRIP).cos()
    geometric=(-beta).exp()/(1-(-beta).exp())**2
    norm=2/(beta*(beta.exp()-1))
    hnorm=2*geometric*(1/beta+2/beta**2+2/beta**3)
    w0=b*ROT.real
    L=230
    nmax=ceil(L/float(w0))+2
    discarded=(nmax+2)*arb(-L).exp()/(1-(-w0).exp())**2
    edge=w0*arb(WIDTH).exp()
    assert edge>a+arb('1.5') and edge>1
    outside=2*w0**(-3)*(-edge).exp()*(edge**2+2*edge+2)/(1-(-edge).exp())**2
    def errors(delta,norm):
        trunc=2*(WIDTH+1)*((a+delta)*WIDTH).exp()*discarded+outside
        alias=2*norm*(-(2*arb.pi()*H-k*(T+2))/STRIP).exp()/(1-(-2*arb.pi()*H/STRIP).exp())
        return (trunc+alias).upper()
    err=errors(0,norm)
    herr=errors(arb(3)/2,hnorm)
    if name=='f':
        co=theta_coefficients(q,nmax)
        block=80
        polys=[acb_poly(co[j:j+block]) for j in range(0,len(co),block)]
    else:
        chars=[0 if n%q==0 else (n if pow(n,(q-1)//2,q)==1 else -n) for n in range(isqrt(nmax)+1)]
    vals=[]
    for j in range(WIDTH*H+1):
        u=arb(j)/H
        B=b*u.exp()
        w=B*ROT.real
        N=ceil(L/float(w))+1
        assert N<=nmax and w*N>L
        z=(-B*ROT).exp()
        if name=='f':
            # Short Horner blocks avoid exponential wrapping of rectangular
            # complex error intervals near the unit circle. Direct powers give
            # each block an independent enclosure.
            zb=z**block
            sm=sum((polys[i](z)*zb**i for i in range(1+N//block)),acb(0))
        else:
            sm=sum((chars[n]*z**(n*n) for n in range(1,isqrt(N)+1) if chars[n]),acb(0))
        vals.append((a*acb(u,PHI)).exp()*sm/H)
    return vals,k,err,herr


def horizontal_count(q,name,vals,k,herr):
    size=141
    ts=[acb(0) for _ in range(size)]
    for j,v in enumerate(vals):
        y=arb(j)/H
        z=v*acb(k*arb(3)/4*y,k*T*y).exp()
        zz=v.conjugate()*acb(-k*arb(3)/4*y,-k*T*y).exp() if j else acb(0)
        power=arb(1)
        for n in range(size):
            ts[n]+=power*(z+zz if n%2==0 else z-zz)
            power*=y/(n+1)
    assert 10**6*(arb(3)*WIDTH/2).exp()<10**18
    err=(herr+arb(10)**18*(arb(3)*WIDTH/4)**size/factorial(size)).upper()
    def at(s):
        x=k*(s-arb(5)/4)
        out=acb(0)
        for v in reversed(ts):out=out*x+v
        return out+acb(arb(0,err),arb(0,err))
    def change(l,r,depth=0):
        m=(l+r)/2
        box=at(arb(m,(r-l)/2))
        if box.real.contains(0) and box.imag.contains(0):
            assert depth<26
            return change(l,m,depth+1)+change(m,r,depth+1)
        ratio=at(r)/at(l)
        assert not ratio.imag.contains(0) or ratio.real>0
        return ratio.arg()
    s=acb(2,T)
    z=s if name=='f' else (s+1)/2
    qfac=arb(q).sqrt()/(2*arb.pi()) if name=='f' else q/arb.pi()
    g=z.lgamma()+z*qfac.log()
    end=at(arb(2))*acb(0,PHI*k*arb(3)/2).exp()
    arg_l=(end/acb(0,g.imag).exp()).arg()
    count=(g.imag+arg_l-change(arb(1)/2,arb(2))-PHI*k*arb(3)/2)/arb.pi()
    assert count.unique_fmpz() is not None
    return int(count.unique_fmpz())


def boxes(vals,k,err):
    grid=[acb(0)]*SIZE
    grid[0]=vals[0].real
    for j in range(1,len(vals)):
        grid[j]=vals[j].conjugate()
        grid[SIZE-j]=vals[j]
    fft=acb.dft(grid)
    del grid
    dt=2*arb.pi()*H/(SIZE*k)
    normsample=abs(vals[0])+2*sum(abs(v) for v in vals[1:])
    assert normsample<10**6,normsample
    error=(err+arb(10)**6*(WIDTH*k*dt)**ORDER*factorial(ORDER//2)**2/factorial(ORDER)).upper()
    print('sampling/error',dt.str(8),error.str(8),flush=True)
    mid=ORDER//2-1
    stop=ceil((T+1)/float(dt))+2
    # Only the certified signs and final winding count enter the proof.
    fs=np.array([float(fft[j%SIZE].real) for j in range(-mid,stop+ORDER)])
    ww=np.array([(-1)**i*comb(ORDER-1,i) for i in range(ORDER)],dtype=float)
    ind=np.arange(ORDER)
    samples=np.zeros((stop,SUB))
    samples[:,0]=fs[mid:mid+stop]
    for r in range(1,SUB):
        weights=ww/(mid+r/SUB-ind)
        weights/=sum(weights)
        samples[:,r]=np.correlate(fs,weights,'valid')[:stop]
    flat=samples.ravel()
    changes=np.flatnonzero(np.signbit(flat[:-1])!=np.signbit(flat[1:]))
    out=[]
    E=arb(0,error)
    icoeff=[(-1)**i*comb(ORDER-1,i) for i in range(ORDER)]
    delta=arb('4e-9')
    for idx in changes:
        cell=int(idx//SUB)
        base=cell-mid
        l=mid+(idx%SUB)/SUB
        r=l+1/SUB
        yy=fs[cell:cell+ORDER]
        sg=flat[idx]>0
        for _ in range(35):
            x=(l+r)/2
            coeff=ww/(x-ind)
            sign=np.dot(coeff,yy)/sum(coeff)>0
            if sign==sg:l=x
            else:r=x
        t=float(dt)*(base+(l+r)/2)
        if t>T: continue
        assert t>0
        exact=[fft[(base+j)%SIZE].real for j in range(ORDER)]
        def ev(t):
            x=t/dt-base
            assert mid-1 < x and x < mid+2
            weights=[v/(x-j) for j,v in enumerate(icoeff)]
            val=sum(v*y for v,y in zip(weights,exact))/sum(weights)
            # On these three central cells each half-product is bounded by
            # (ORDER/2+1)!, allowing a full extra spacing on either half.
            return val+(ORDER//2+1)**2*E
        a=arb(str(t))-delta
        b=arb(str(t))+delta
        assert b<T and (not out or a>arb(str(out[-1]))+delta)
        assert ev(a)*ev(b)<0,(t,ev(a),ev(b))
        out.append(t)
    return out


if __name__=='__main__':
    q,name=int(sys.argv[1]),sys.argv[2]
    st=time.monotonic()
    vs,k,err,herr=setup(q,name)
    print(q,name,'weights',round(time.monotonic()-st,2),flush=True)
    root=boxes(vs,k,err)
    print(q,name,'sign changes',len(root),round(time.monotonic()-st,2),flush=True)
    n=horizontal_count(q,name,vs,k,herr)
    assert n==len(root),(q,name,n,len(root))
    earlier=json.loads((ROOT/'race-zeros'/f'certified{q}-{name}-2400.json').read_text())
    old=[v for v in earlier['positive_zeros'] if v<2400]
    assert len(old)==sum(v<2400 for v in root)
    assert all(abs(x-y)<4.6e-9 for x,y in zip(old,root))
    (HERE/f'certified{q}-{name}-{T}.json').write_text(json.dumps(dict(radius=4.1e-9,positive_zeros=root),separators=(',',':')))
    (HERE/f'high{q}-{name}-{T}.json').write_text(json.dumps({'counts':{str(T):[len(root),n]},'height':T},separators=(',',':')))
    print(q,name,'certified',n,'wall',round(time.monotonic()-st,2),flush=True)
