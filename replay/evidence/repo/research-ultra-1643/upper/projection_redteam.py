"""Alternative interval certificate for q and C*B: raw Chebyshev tails only."""
import argparse,hashlib,json,math,sys
from fractions import Fraction as F
from pathlib import Path
from flint import arb,ctx

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];HEIGHT=HERE.parent/'height'
WORK=(Path(__file__).resolve().parents[3] / "old-work")
sys.path.insert(0,str(HEIGHT));from relations10000 import load_full
from baseline import read,enclose,ceil_percent

def ball(x):return arb(x.numerator)/x.denominator
def round12(v):return arb(round(v*10**12))/10**12
def x_times(a):
    out=[arb(0)]*(1+len(a))
    for i,v in enumerate(a):out[i+1]+=v/2;out[abs(i-1)]+=v/2
    return out
def pad(a,n):return a+[arb(0)]*(n-len(a))
def boundstr(v,e=24):return F(int((v*10**e).upper().ceil().unique_fmpz()),10**e)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--basis-order',type=int,choices=[0,2],default=0);args=parser.parse_args();basis=args.basis_order
    ctx.prec=1250;Q,rows=load_full(WORK);import weight_qp
    weight_qp.Q=Q;ctx.prec=1250;A,em=weight_qp.torus(80,422,rows)
    gam=[arb(r[0],1)/Q for r in rows];aa=[arb(r[1])/3/(arb(1)/4+t*t).sqrt() for r,t in zip(rows,gam)];gmax=max(t.upper() for t in gam[:80]);assert gmax<65
    small=[(a,t) for a,t in zip(aa[80:],gam[80:]) if t<5000];middle=[(a,t) for a,t in zip(aa[80:],gam[80:]) if t>5000];assert (len(small),len(middle))==(18469,21858) and all(t<10000 for a,t in middle)
    var=sum(a*a/2 for a,t in small);d=420;N=2*d+3
    cert=ROOT/'research-new-moment/wide23-420-mix603.json';assert hashlib.sha256(cert.read_bytes()).hexdigest()=='96f84e680729820cee37ccbe37abf1db09e58c2337c092b2c507d155bb06eb5f'
    cols=[]
    for row in json.loads(cert.read_bytes())['sets']:
        if row is None:cols.append([arb(0)]*4);continue
        p,q,C,c,s,_=row;b0,b1,b2=map(round12,q);C,c,s=map(round12,[C,c,s]);cols.append([b0-b1*c/s+b2*c*c/s**2,b1/s-2*b2*c/s**2,b2/s**2,C])
    # Folded discrete cosine transform gives four ordinary polynomials in the head Z.
    cs=[(2*k*arb.pi()/N).cos() for k in range(N)];sn=[(arb(2)/(d+2)).sqrt()*((i+1)*arb.pi()/(d+2)).sin() for i in range(d+1)];modes=[[] for _ in cols[0]]
    for k in range(d+1):
        kfac=sum(sn[i]*sn[i+k] for i in range(d+1-k))*(1 if k==0 else 2)/N
        prod=[kfac*(1 if j==0 else 2)*cs[(k*j)%N] for j in range(d+2)]
        for c,v in enumerate(modes):v.append(sum(w*row[c] for w,row in zip(prod,cols)))
    f0,f1,f2,C=modes;n=d+3
    def x_center(v):return [(a/2+A*b) for a,b in zip(pad(v,len(v)+1),x_times(v))]
    cx1=x_center(f1);cx2=x_center(f2);ccx2=x_center(cx2)
    constant=[v+w+t+var*z for v,w,t,z in zip(pad(f0,n),pad(cx1,n),pad(ccx2,n),pad(f2,n))]
    first=[v+2*w for v,w in zip(pad(f1,n),pad(cx2,n))];second=pad(f2,n);C=pad(C,n)
    def energies(v):
        # At k>=0 a constant of our choice may be subtracted from the entire
        # high-coefficient remainder. The optimum constant is its formal Haar mean.
        suf=arb(0);mu=arb(0);lin=arb(0);squ=arb(0);res=[None]*(n+1);res[-1]=arb(0)
        vu=(1+em[2])/2;vuu=(3+4*em[2]+em[4])/8-vu**2;assert vu>0 and vuu>0
        for i in reversed(range(n)):
            gg=(em[2*i]+1)/2
            cross=sum((v[j]*(em[i+j]+em[j-i]) for j in range(i+1,n)),arb(0))
            suf+=v[i]*(v[i]*gg+cross);mu+=v[i]*em[i]
            lin+=v[i]*(em[i+1]+em[abs(i-1)])/2
            squ+=v[i]*((em[i+2]+em[abs(i-2)])/4+(arb(1)/2-vu)*em[i]);remaining=suf-mu**2
            if basis==2 and i>=2:remaining-=lin**2/vu
            if basis==2 and i>=3:remaining-=squ**2/vuu
            res[i]=remaining.upper()
        full=suf.upper();assert all(x>=0 for x in res)
        # All degrees <=k may be removed; any one of these remainders suffices.
        best=[full]
        for k in range(n):best.append(min(best[-1],res[k+1]))
        return best
    es=[energies(v) for v in [constant,first,second,C]]
    def loss(es,bound):
        assert bound>=0
        k=int((arb(bound)/gmax).lower().floor().unique_fmpz())
        k=max(-1,min(k,n-1));return es[k+1]
    def shifted(es,lo,hi):
        assert 0<=lo<=hi<=10000
        return (loss(es,10000-hi)+loss(es,10000+lo))/2
    # Non-overlapping signed carriers. Range enclosure intentionally uses
    # a different width (20), while respecting 2*T=L exactly.
    step=20;buckets={}
    for a,t in small:
        ub=step*int((t/step).upper().ceil().unique_fmpz());v,w=buckets.get(ub,(arb(0),arb(0)));buckets[ub]=v+a*a,w+a**4
    s1=arb(0);s2=arb(0);e1=arb(0);e2=arb(0)
    def add(w,lo,hi):return w*shifted(es[2],lo,hi)
    for hi,(a,b) in buckets.items():
        e1+=a/2*shifted(es[1],hi-step,hi);s1+=a/2
        diag=b/8;within=(a*a-b)/4;e2+=add(diag+within,2*hi-2*step,2*hi)+add(within,0,step);s2+=diag+2*within
        for hj,(c,_) in buckets.items():
            if hj>=hi:continue
            w=a*c/2;e2+=add(w,hi+hj-2*step,hi+hj)+add(w,max(0,hi-hj-step),hi-hj+step);s2+=2*w
    assert s1.overlaps(var)
    assert s2.overlaps(2*var**2-3*sum(a**4 for a,t in small)/8)
    eq=loss(es[0],10000)+e1+e2
    ec=sum(a*a/4*(loss(es[3],10000-t)+loss(es[3],10000+t)) for a,t in middle)
    vfar=F(json.loads((HEIGHT/'final-T5000-L10000-v1.json').read_bytes())['variance_above_10000_upper'])
    tri=(eq.sqrt()+2*ec.sqrt())*ball(vfar).sqrt();orth=(eq+4*ec).sqrt()*ball(vfar).sqrt()
    record=dict(method='Chebyshev suffix polynomials and exact low-degree moment subtraction',explicit_basis_order=basis,q_energy_upper=str(boundstr(eq)),cb_energy_upper=str(boundstr(ec)),q_norm_upper=str(boundstr(eq.sqrt())),cb_norm_upper=str(boundstr(ec.sqrt())),triangle_correlation_upper=str(boundstr(tri)),disjoint_correlation_upper=str(boundstr(orth)),primary_grams=4,cut=10000,small_wave_count=len(small),middle_wave_count=len(middle),bucket=step)
    ref=F(json.loads((HEIGHT/'final-T5000-L10000-v1.json').read_bytes())['linear_upper']);norm=boundstr(tri)
    for tag in ['plain','free3']:
        result=json.loads((HERE/f'final-{tag}.json').read_bytes());u=F(result['normalized_density_upper'])-ref+norm
        record[tag+'_percent_upper']=ceil_percent(u);record[tag+'_probability_upper']=str(u)
        w=u-norm+boundstr(orth);record[tag+'_disjoint_percent_upper']=ceil_percent(w);record[tag+'_disjoint_probability_upper']=str(w)
    out=HERE/f'projection-redteam{str(basis) if basis else ""}.json';out.write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record,indent=2),flush=True)

if __name__=='__main__':main()
