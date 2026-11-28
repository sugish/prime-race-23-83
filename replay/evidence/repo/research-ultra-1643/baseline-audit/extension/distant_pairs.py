"""All pairs beyond a direct index cutoff, by integer trigonometric prefix sums."""
import argparse
import json
from fractions import Fraction
from pathlib import Path
from time import monotonic
from flint import arb,ctx
from lag_kernels import HERE,ROOT,load,sha,pretty,SCALE

COORD=10**10
PHASE=10**10
WEIGHT=10**24


def floor(x):return int(x.lower().floor().unique_fmpz())
def ceil(x):return int(x.upper().ceil().unique_fmpz())


def phase(x):
    scaled=x*PHASE
    k=int(scaled.mid().floor().unique_fmpz())
    return k,ceil(abs(scaled-k))


def one_band(boxes,b,near,divisions):
    cosines=[];sines=[];lows=[];highs=[];weights=[];mult=[]
    prefixes=[[0] for _ in range(6)]
    eps=0
    for z,m,w in boxes:
        si,co=(b*z).sin_cos()
        c,ec=phase(co);s,es=phase(si)
        eps=max(eps,ec,es)
        wi=floor(w*WEIGHT)
        assert wi>0
        for dest,t in zip(prefixes,(m,m*wi,m*c,m*s,m*wi*c,m*wi*s),strict=True):
            dest.append(dest[-1]+t)
        cosines.append(c);sines.append(s);weights.append(wi);mult.append(m)
        lows.append(floor(z*COORD));highs.append(ceil(z*COORD))
    # For each phase component, the true value has absolute value at most one.
    floor1=PHASE**2-4*eps*PHASE-2*eps**2
    assert floor1>0
    n=len(boxes);answer=groups=eligible=0
    scale_num=2*COORD**2*SCALE
    scale_den=18*b**2*WEIGHT*PHASE**2
    z0,zw,zc,zs,zwc,zws=prefixes
    for i in range(n-near-1):
        j=i+near+1
        m,w,c,s=mult[i],weights[i],cosines[i],sines[i]
        while j<n:
            k=min(n,j+max(1,(j-i)//divisions))
            span=highs[k-1]-lows[i]
            assert span>0
            weighted_count=w*(z0[k]-z0[j])+zw[k]-zw[j]
            weighted_cos=w*(zc[k]-zc[j])+zwc[k]-zwc[j]
            weighted_sin=w*(zs[k]-zs[j])+zws[k]-zws[j]
            numerator=floor1*weighted_count-c*weighted_cos-s*weighted_sin
            if numerator>0:
                answer+=m*scale_num*numerator//(scale_den*span**2)
            groups+=1
            eligible+=k-j
            j=k
    assert eligible==(n-near-1)*(n-near)//2
    return Fraction(answer,SCALE),{'distant_pairs':eligible,'groups':groups,'phase_tick_error':eps}


def run(d,top,tables,witness,divisions):
    ctx.prec=120
    direct=json.loads(witness.read_bytes())
    assert direct['D']==-d and direct['upper_cutoff']==top and direct['status']=='certified'
    boxes,hashes=load(tables,d,top)
    assert hashes==direct['root_tables_sha256'] and len(boxes)==direct['root_count']
    near=direct['successors']
    total_pairs=len(boxes)*(len(boxes)-1)//2
    sums={};details={};t0=monotonic()
    for band,credit in direct['gain_lower'].items():
        far,stats=one_band(boxes,int(band),near,divisions)
        assert far>0 and direct['pair_count']+stats['distant_pairs']==total_pairs
        sums[band]=str(Fraction(credit)+far)
        details[band]={**stats,'distant_gain_lower':str(far),'decimal_lower':pretty(far)}
        print('PASS distant pairs',d,top,band,'gain',pretty(far),stats,'seconds',round(monotonic()-t0),flush=True)
    out=dict(direct)
    out.update(gain_lower=sums,decimal_lower={b:pretty(Fraction(f)) for b,f in sums.items()},
               pair_count=total_pairs,direct_pair_count=direct['pair_count'],distant=details,
               subdivisions=divisions,phase_scale=PHASE,coordinate_scale=COORD,weight_scale=WEIGHT,
               direct_witness_sha256=sha(witness),distant_verifier_sha256=sha(Path(__file__)))
    name=HERE/f'all-pairs-{d}-h{top}-direct{near}-split{divisions}.json'
    name.write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print('PASS all known pairs',d,top,total_pairs,name,flush=True)


if __name__=='__main__':
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('d',type=int);q.add_argument('top',type=int)
    q.add_argument('chi',type=Path);q.add_argument('f',type=Path);q.add_argument('witness',type=Path)
    q.add_argument('--divisions',type=int,default=8)
    a=q.parse_args()
    assert __debug__ and 1<=a.divisions<=128
    run(a.d,a.top,[a.chi,a.f],a.witness,a.divisions)
