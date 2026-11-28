"""Independent high-pass bound for the fixed n120 proof, at T=1500 or 2300.

Only the 650-digit zero data, the shape, the far variance, and finite relation
certificates are shared. A small polynomial approximant has uniformly bounded
frequency support. Its residual energy is evaluated in Arb without derivative
Grams, analytic continuations, or the previously saved per-cut norms.
"""
import argparse
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np
from flint import arb, arb_mat, arb_poly, ctx

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
sys.path.insert(0, str(PROJECT / 'arithmetic'))
import certified650

CUTS = [5000,5050,5100,5200,5350,5500,5750,6000,6500,7000,8000,9000,10000]

def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def sha(p):
    return sha256(p.read_bytes()).hexdigest()

def torus_gram(amps, d):
    # E exp(z*S/A) is the product of the individual I0(z*a/A).
    A=sum(amps);degree=2*d;mg=arb_poly([1])
    for a in amps:
        square=(a/(2*A))**2
        vals=[arb(1)]
        for j in range(1,degree//2+1):
            vals.extend((arb(0),vals[-1]*square/(j*j)))
        mg=(mg*arb_poly(vals)).truncate(degree+1)
    even=[mg[2*j]*math.factorial(2*j) for j in range(degree//2+1)]
    em=[arb(1),arb(0)];a,b=arb_poly([1]),arb_poly([0,1]);x2=arb_poly([0,2])
    for j in range(2,degree+1):
        a,b=b,x2*b-a
        em.append(sum((b[2*i]*v for i,v in enumerate(even[:j//2+1])),arb(0)) if j%2==0 else arb(0))
    G=arb_mat([[(em[i+j]+em[abs(i-j)])/2 for j in range(d+1)] for i in range(d+1)])
    return A,G

def times_x(co):
    ret=[arb(0)]*(len(co)+1)
    for i,v in enumerate(co):
        ret[i+1]+=v/2
        ret[abs(i-1)]+=v/2
    return ret

def derivative(co):
    # T_j' = j U_(j-1); U_(j-1) has alternating Chebyshev modes.
    return [sum((j*co[j] for j in range(i+1,len(co),2)),arb(0))*(1 if i==0 else 2)
            for i in range(len(co))]

def coefficients(lines,A,var):
    # q_j((A*z+U-1/2-c)/s) with constant-sector mean of U^2 absorbed.
    d=len(lines)-2;N=2*d+3
    sin=[((k+1)*arb.pi()/(d+2)).sin() for k in range(d+1)]
    kernel=[2*sum(a*b for a,b in zip(sin,sin[k:]))/(d+2) for k in range(d+1)]
    cmat=[[(2*k*j*arb.pi()/N).cos() for k in range(d+1)] for j in range(len(lines)) if lines[j] is not None]
    polys=[[arb(0)]*(d+3) for _ in range(4)]
    rat=lambda x:arb(round(x*10**12))/10**12
    for (j,line),cosines in zip(((j,v) for j,v in enumerate(lines) if v is not None),cmat):
        _,q,cap,center,scale,_=line
        q0,q1,q2=map(rat,q);C,c,s=map(rat,(cap,center,scale))
        w=[((1 if j==0 else 2)*(1 if k==0 else 2))*kernel[k]*v/N for k,v in enumerate(cosines)]
        xw=times_x(w);x2w=times_x(xw)
        w+= [arb(0)]*2;xw+=[arb(0)]
        u=-arb(1)/2-c
        alpha=q0+q1*u/s+q2*(u*u+var)/(s*s)
        beta=A*(q1/s+2*q2*u/(s*s))
        for k in range(d+3):
            polys[0][k]+=alpha*w[k]+beta*xw[k]+q2*(A/s)**2*x2w[k]
            polys[1][k]+=(q1/s+2*q2*u/s**2)*w[k]+2*q2*A/s**2*xw[k]
            polys[2][k]+=q2/s**2*w[k]
            polys[3][k]+=C*w[k]
    return polys

def projected_residuals(polys,G,degree_list):
    """Use a floating point proposal only as coefficients, then enclose the exact residual."""
    n=len(polys[0]);p=len(polys)
    coeff=arb_mat([[v[i] for v in polys] for i in range(n)])
    h=G*coeff
    E=coeff.transpose()*h
    gf=np.array([[float(G[i,j]) for j in range(n)] for i in range(n)])
    hf=np.array([[float(h[i,j]) for j in range(p)] for i in range(n)])
    out={-1:[E[j,j].upper() for j in range(p)]}
    for k in sorted(degree_list):
        if k<0:continue
        assert k<n
        m=k+1
        vals,vectors=np.linalg.eigh(gf[:m,:m])
        use=vals>max(vals[-1]*2e-13,1e-15)
        approx=(vectors[:,use]/vals[use])@(vectors[:,use].T@hf[:m])
        b=arb_mat([[arb(float(approx[i,j])) for j in range(p)] for i in range(m)])
        cg=arb_mat([[G[i,j] for j in range(m)] for i in range(m)])
        ch=arb_mat([[h[i,j] for j in range(p)] for i in range(m)])
        residual=E+b.transpose()*(cg*b-2*ch)
        prev=out[max(out)]
        row=[min(prev[j],residual[j,j].upper()) for j in range(p)]
        assert all(x>0 for x in row)
        out[k]=row
    return out

def band_variances(work,remote):
    var=[arb(0)]*len(CUTS)
    var[-1]=arb(remote.numerator)/remote.denominator
    for tag,m in [('chi',1),('f',2)]:
        loc=work/'race-three-high'
        data=json.loads((loc/f'certified83-{tag}-10000.json').read_text(),parse_float=Decimal)
        zs=[arb(str(v),str(data['radius']+Decimal('2e-13'))) for v in data['positive_zeros']]
        assert all(z<10000 or z>10000 for z in zs)
        assert read(loc/f'high83-{tag}-10000.json')['counts']['10000']==[sum(z<10000 for z in zs)]*2
        for i,(a,b) in enumerate(zip(CUTS,CUTS[1:])):
            assert all((z>a or z<a) and (z>b or z<b) for z in zs)
            var[i]+=sum((arb(m*m)/18/(arb(1)/4+z*z) for z in zs if a<z<b),arb(0))
    return var

def sector_weights(groups,cut,bucket,degree):
    # E of each complex-conjugate pair is split between two shifted real-core tails.
    weights=[{} for _ in range(4)]
    def add(col,low,high,energy):
        for h in [cut-high,cut+low]:
            k=degree(h)
            weights[col][k]=weights[col].get(k,arb(0))+energy/2
    weights[0][degree(cut)]=arb(1)
    low,mid=groups
    for e,(sq,fourth) in low.items():
        add(1,e-bucket,e,sq/2)
        add(2,2*(e-bucket),2*e,fourth/8)
        within=(sq**2-fourth)/4
        add(2,2*(e-bucket),2*e,within)
        add(2,0,bucket,within)
        for f,(s,_) in low.items():
            if f<e:
                add(2,e+f-2*bucket,e+f,sq*s/2)
                add(2,max(0,e-f-bucket),e-f+bucket,sq*s/2)
    for (left,right),sq in mid.items():
        add(3,left,right,sq/2)
    return weights

def main(work,out,T):
    ctx.prec=1500
    basis=HERE/f'n120-d420-t{T}-cap28.json'
    tail=PROJECT/'parent/variance-83-v1.json'
    arithmetic=PROJECT/'arithmetic'
    join=arithmetic/f'joined83-n120-d420-t{T}-l5000.json'
    four=arithmetic/('four83-n120-h844-t1500-p650.json' if T==1500 else 'near-four83-120-0-844-0-2300-p650.json')
    mixed=arithmetic/f'mixed83-n120-d420-t{T}-l5000-p650.json'
    fixed=PROJECT/'new-audit'/('n120-cap28-v1.json' if T==1500 else 'n120-cap28-2300-v1.json')
    base=read(basis);remote=read(tail);jinfo=read(join);ref=read(fixed)
    assert (base['n'],base['d'],base['T'])==(120,420,T)
    assert (remote['D'],remote['height'],remote['status'])==(-83,10000,'certified')
    assert (jinfo['D'],jinfo['core'],jinfo['degree'],jinfo['T'],jinfo['L'],jinfo['rank'],jinfo['unresolved'])==(-83,120,420,T,5000,121,0)
    assert jinfo['first_n_order_agrees_with_450'] and jinfo['every_cut_membership_agrees']
    assert ref['status']=='certified'
    for p in (basis,tail,four,mixed):
        assert ref['dependencies_sha256'][p.name]==sha(p)
    assert jinfo['four_sha256']==sha(four) and jinfo['mixed_sha256']==sha(mixed)
    Q,rr,sources=certified650.load(work,120)
    f,m=read(four),read(mixed)
    assert f['H']==844 and m['H']==842 and f['unresolved']==m['unresolved']==0
    assert f['source_sha256']==m['source_sha256']==jinfo['source_sha256']==sources
    assert f['core_sha256']==m['core_sha256']==sha256(str([t for t,*_ in rr[:120]]).encode()).hexdigest()
    tt=[arb(t,1)/Q for t,_,_,_ in rr]
    aa=[arb(m)/3/(arb(1)/4+t*t).sqrt() for (_,m,_,_),t in zip(rr,tt)]
    assert all(t<T or t>T for t in tt)
    assert all(t<T for t in tt[:120])
    hmax=max(t.upper() for t in tt[:120])
    def degree(t):
        if t<=0:return -1
        k=int((arb(t)/hmax).lower().floor().unique_fmpz())
        if k>8:k-=k%4
        assert k*hmax<t
        return min(k,422)
    bucket=32;low={};mid={}
    for t,a in zip(tt[120:],aa[120:]):
        edge=bucket*int((t/bucket).upper().ceil().unique_fmpz())
        assert edge-bucket<t<edge
        if t<T:
            s2,s4=low.get(edge,(arb(0),arb(0)));low[edge]=(s2+a**2,s4+a**4)
        else:
            interval=max(T,edge-bucket),min(5000,edge)
            assert interval[0]<t<interval[1]
            mid[interval]=mid.get(interval,arb(0))+a*a
    var=sum(v[0]/2 for v in low.values())
    A,G=torus_gram(aa[:120],422)
    polys=coefficients(base['sets'],A,var)
    weights=[sector_weights((low,mid),cut,bucket,degree) for cut in CUTS]
    degrees={k for cols in weights for col in cols for k in col}
    print('maximum head ordinate',hmax.str(12),'core degrees',sorted(degrees),flush=True)
    # Z=S/A, D=d/dt. Conditional on the cosines of the head phases, the
    # signs of all sines are independent on the finite torus moments used
    # here. E[(DZ)^2|cos] <= M2, E[(DZ)^4|cos] <= 3*M2^2, and the
    # pointwise bound |D^2 Z| <= M1 holds. These are polynomial-moment
    # statements (degrees at most 844) justified by the homogeneous test.
    M2=sum((a*t/A)**2 for a,t in zip(aa[:120],tt[:120]))
    M1=sum(a*t*t/A for a,t in zip(aa[:120],tt[:120]))
    first_deriv=[derivative(co) for co in polys]
    second_deriv=[derivative(co) for co in first_deriv]
    needed=degrees|{max(-1,k-j) for k in degrees for j in (1,2)}
    rows=projected_residuals(polys+first_deriv+second_deriv,G,needed)
    errors={k:r[:4] for k,r in rows.items()}
    for k in sorted(degrees):
        if k<=0:continue
        h=k*hmax
        # The removed approximants have degree at most k-1 or k-2. After
        # multiplication by DZ, D^2 Z, or (DZ)^2, support is <= k*hmax.
        # The actual spectral threshold used to form this bucket is strictly
        # greater. Different approximants may be used for the two terms of
        # D²f=f''(DZ)²+f'D²Z, because each removed product has low support.
        for j in range(4):
            one=rows[k-1][4+j]
            two=rows[max(-1,k-2)][8+j]
            first=M2*one/h**2
            second=(arb(3).sqrt()*M2*two.sqrt()+M1*one.sqrt())**2/h**4
            errors[k][j]=min(errors[k][j],first.upper(),second.upper())
    norms=[]
    for cut,cols in zip(CUTS,weights):
        sq=[sum((w*errors[k][c] for k,w in col.items()),arb(0)) for c,col in enumerate(cols)]
        z=(sum(sq[:3])+4*sq[3]).sqrt()
        norms.append(z)
        print('cut',cut,'combined norm',z.str(15),'q norm',sum(sq[:3]).sqrt().str(10),
              'CB norm',sq[3].sqrt().str(10),flush=True)
    bands=band_variances(work,Fraction(remote['variance_upper']))
    best=[arb(0)]
    for j in range(1,len(CUTS)+1):
        best.append(min((best[i]+norms[i]*sum(bands[i:j]).sqrt()).upper() for i in range(j)))
    denominator=10**24
    price=Fraction(int((best[-1]*denominator).upper().ceil().unique_fmpz()),denominator)
    bound=100*(Fraction(ref['direct_quartic_lower'])-sum(Fraction(ref[k]) for k in
        ('diagonal_upper','curvature_upper','rounding_upper','added_curvature_upper'))-price)
    upper23=Fraction('4.063772204484051599487')
    rounded=Fraction(math.floor(bound*denominator),denominator)
    result=dict(status='certified',D=-83,n=120,T=T,L=5000,source_sha256=sources,
                dependencies={p.name:sha(p) for p in (basis,tail,join,four,mixed,fixed,Path(__file__))},
                coarse_linear_upper=str(price),lower_percent=str(rounded),upper23_percent=str(upper23),
                strict_order=bool(rounded>upper23),gap_percent=str(rounded-upper23),
                cuts=CUTS,combined_norm_upper=[str(Fraction(int((x*denominator).upper().ceil().unique_fmpz()),denominator)) for x in norms])
    out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('certified linear upper',float(price),'lower percent',float(rounded),'order',result['strict_order'],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--T',type=int,choices=[1500,2300],default=1500)
    args=p.parse_args();main(args.work,args.out,args.T)
