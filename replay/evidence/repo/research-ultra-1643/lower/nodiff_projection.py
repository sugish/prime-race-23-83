"""Certify the optimal scalar-polynomial L2 projection without any time derivatives."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path

from flint import arb, arb_mat, ctx
import audit_linear_n120 as basis
from reprice2300 import validate_variance

HERE=basis.HERE
PROJECT=basis.PROJECT

def optimal_projection(G,polys,degrees):
    width=len(polys[0]);cols=len(polys);edge=max(degrees)
    P=arb_mat([[q[i] for q in polys] for i in range(width)])
    GP=G*P
    full=P.transpose()*GP
    residual=[full[j,j] for j in range(cols)]
    answer={-1:residual.copy()}
    left=[];z=[]
    # All odd moments vanish by symmetry. The two parity blocks therefore
    # have exact zeros between them. Ordinary interval Cholesky with positive
    # pivots certifies each real leading principal block as positive definite.
    for i in range(edge+1):
        v=[arb(0)]*(i+1)
        for j in range(i%2,i+1,2):
            entry=G[i,j]-sum((v[r]*left[j][r] for r in range(i%2,j,2)),arb(0)) if j<i else G[i,i]-sum((v[r]**2 for r in range(i%2,i,2)),arb(0))
            if j<i:v[j]=entry/left[j][j]
            else:
                if not entry>0:raise ArithmeticError(f'cannot certify positive Cholesky pivot {i}: {entry.str(6)}')
                v[j]=entry.sqrt()
        left.append(v)
        next_z=[(GP[i,c]-sum((v[r]*z[r][c] for r in range(i%2,i,2)),arb(0)))/v[i] for c in range(cols)]
        z.append(next_z)
        for c in range(cols):
            residual[c]-=next_z[c]**2
            assert residual[c].upper()>=0
        if i in degrees:answer[i]=residual.copy()
    return answer

def exact_bound(x,up):
    den=10**24
    v=x*den
    n=int((v.upper().ceil() if up else v.lower().floor()).unique_fmpz())
    return Fraction(n,den)

def thresholds(degrees,norm,bands):
    # Grouped Cauchy bounds and a monotone dual for the disjoint bands.
    dp=[arb(0)]
    for j in range(1,len(bands)+1):
        dp.append(min((dp[i]+norm[i]*sum(bands[i:j]).sqrt()).upper() for i in range(j)))
    mass=[float(v)**2 for v in norm]+[0.]
    for i in reversed(range(len(norm)-1)):mass[i]=max(mass[i],mass[i+1])
    pools=[]
    for i,v in enumerate(bands):
        pools.append((1,float(v),max(mass[i]-mass[i+1],1e-200)))
        while len(pools)>1:
            a,b=pools[-2:]
            if a[1]/a[2]<=b[1]/b[2]:break
            pools[-2:]=[tuple(x+y for x,y in zip(a,b))]
    total,last=arb(0),arb(0)
    for i,(t,v) in enumerate(zip([arb(math.sqrt(y/x)) for n,y,x in pools for _ in range(n)],bands)):
        assert t>=last and t>0
        total+=v/t+(t-last)*norm[i]**2
        last=t
    return min(dp[-1],(total/2).upper()),dp[-1]

def run(a):
    ctx.prec=a.bits
    shape=HERE/'n120-d420-t2300-cap28.json'
    direct=PROJECT/'new-audit/n120-cap28-2300-v2.json'
    tail=PROJECT/'parent/variance-83-v2.json'
    joined=PROJECT/'arithmetic/joined83-n120-d420-t2300-l5000.json'
    model=basis.read(shape);ref=basis.read(direct);j=basis.read(joined)
    assert (j['core'],j['degree'],j['T'],j['L'],j['rank'],j['unresolved'])==(120,420,2300,5000,121,0)
    assert j['first_n_order_agrees_with_450'] and j['every_cut_membership_agrees']
    assert (ref['status'],ref['T'])==('certified',2300) and ref['dependencies_sha256'][shape.name]==basis.sha(shape)
    remote,tailsha,band=validate_variance(tail)
    assert band==19 and tailsha==ref['dependencies_sha256'][tail.name]
    Q,rr,sources=basis.certified650.load(a.work,120);assert sources==j['source_sha256']
    four=PROJECT/'arithmetic/near-four83-120-0-844-0-2300-p650.json'
    mixed=PROJECT/'arithmetic/mixed83-n120-d420-t2300-l5000-p650.json'
    assert j['four_sha256']==basis.sha(four) and j['mixed_sha256']==basis.sha(mixed)
    headsha=sha256(str([t for t,*_ in rr[:120]]).encode()).hexdigest()
    for p,H in [(four,844),(mixed,842)]:
        cert=basis.read(p)
        assert cert['core_sha256']==headsha and cert['unresolved']==0 and cert['H']==H
    tt=[arb(t,1)/Q for t,*_ in rr]
    aa=[arb(m)/3/(arb(1)/4+t*t).sqrt() for (_,m,*_),t in zip(rr,tt)]
    hmax=max(t.upper() for t in tt[:120]);bucket=a.bucket
    assert all(t<2300 for t in tt[:120])
    def degree(h):
        if h<=0:return -1
        k=int((arb(h)/hmax).lower().floor().unique_fmpz())
        assert k*hmax<h
        return min(422,k)
    low,mid={},{}
    for t,b in zip(tt[120:],aa[120:]):
        edge=bucket*int((t/bucket).upper().ceil().unique_fmpz())
        assert edge-bucket<t<edge and (t<2300 or t>2300)
        if t<2300:
            e,f=low.get(edge,(arb(0),arb(0)));low[edge]=e+b*b,f+b**4
        else:
            edges=max(2300,edge-bucket),min(5000,edge)
            assert edges[0]<t<edges[1]
            mid[edges]=mid.get(edges,arb(0))+b*b
    var=sum(v[0]/2 for v in low.values())
    A,G=basis.torus_gram(aa[:120],422)
    pp=basis.coefficients(model['sets'],A,var)
    if a.bands==50:basis.CUTS=sorted(set(range(5000,6501,50))|set(range(6500,8001,100))|{8500,9000,9500,10000})
    cuts=basis.CUTS
    ws=[basis.sector_weights((low,mid),cut,bucket,degree) for cut in cuts]
    ks={k for row in ws for col in row for k in col}
    print('count',len(ks),'max degree',max(ks),'bits',ctx.prec,flush=True)
    opt=optimal_projection(G,pp,ks)
    maxgap=max(x.rad().upper()*2 for row in opt.values() for x in row)
    print('optimal projection absolute interval width <=',maxgap.str(8),flush=True)
    if not maxgap<arb('1e-16'):
        raise ArithmeticError('projection enclosure too wide')
    norms=[]
    for cut,row in zip(cuts,ws):
        energy=[sum((w*opt[k][c].upper() for k,w in weights.items()),arb(0)) for c,weights in enumerate(row)]
        norms.append((sum(energy[:3])+4*energy[3]).sqrt().upper())
    bands=basis.band_variances(a.work,remote)
    cost,dp=thresholds(ks,norms,bands)
    cost=exact_bound(cost,True)
    value=100*(Fraction(ref['direct_quartic_lower'])-cost-sum(Fraction(ref[k]) for k in
        ('diagonal_upper','curvature_upper','rounding_upper','added_curvature_upper')))
    pct=Fraction(math.floor(value*10**24),10**24)
    target=Fraction('3.967511271052556688398')
    detail=dict(D=-83,n=120,degree=420,T=2300,L=5000,classification='auxiliary single-variable polynomial projection',
                hypotheses='GRH for both race L-functions; finite relations checked',variance_upper=str(remote),
                primary_shape_sha256=basis.sha(shape),T2300_join_sha256=basis.sha(joined),direct_non_linear_terms_sha256=basis.sha(direct),
                variance_sha256=tailsha,zero_tables_sha256=sources,working_bits=a.bits,bucket_width=bucket,
                projection_degrees=sorted(ks),projection_width_upper=str(exact_bound(maxgap,True)),
                max_projection_width_decimal=maxgap.str(12),cost_upper=str(cost),dp_cost_upper=str(exact_bound(dp,True)),
                lower_percent=str(pct),lower_percent_decimal=f'{int(pct*10**12)//10**12}.{int(pct*10**12)%10**12:012}',
                comparison_23_percent=str(target),gap_to_23=str(pct-target),cuts=cuts,
                combined_norms_upper=[str(exact_bound(x,True)) for x in norms])
    a.out.write_text(json.dumps(detail,indent=2)+'\n',encoding='utf-8')
    print('PASS derivative-free scalar projection',detail['lower_percent_decimal'],'%',flush=True)

if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('work',type=Path);cli.add_argument('out',type=Path)
    cli.add_argument('--bits',type=int,default=1900);cli.add_argument('--bucket',type=int,default=32)
    cli.add_argument('--bands',type=int,choices=[13,50],default=13)
    run(cli.parse_args())
