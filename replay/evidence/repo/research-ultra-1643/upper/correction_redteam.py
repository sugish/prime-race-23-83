"""Direct full DFT and independent kernel formula for the rounded q and C differences."""
import hashlib,json
from pathlib import Path
from fractions import Fraction as F
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def ball(x):x=F(x);return arb(x.numerator)/x.denominator
def quant(x):return arb(round(x*10**12))/10**12
def modes(saved,d):
    rec=json.loads(saved.read_bytes());N=2*d+3;phi=arb.pi()/(d+2);columns=[[] for i in range(4)]
    for row in rec['sets']:
        if row is None:r=[arb(0)]*4
        else:
            _,q,cv,cc,ss,_=row;b0,b1,b2=map(quant,q);c,s=quant(cc),quant(ss)
            r=[b0-b1*c/s+b2*c*c/s**2,b1/s-2*b2*c/s**2,b2/s**2,quant(cv)]
        for arr,v in zip(columns,r):arr.append(v)
    K=[((d+1-k)*(k*phi).cos()+((k+1)*phi).sin()/phi.sin())/(d+2) for k in range(d+1)]
    out=[]
    for arr in columns:
        assert len(arr)==d+2;val=acb.dft([acb(v) for v in arr+arr[:0:-1]]);assert len(val)==N and all(v.imag.contains(0) for v in val)
        out.append([(2 if k else 1)*K[k]*val[k].real/N for k in range(d+1)])
    return out,K
def main():
    ctx.prec=350;old=ROOT/'research-new-moment/wide23-420-mix603.json';base,_=modes(old,420);X=arb(10098)/1000;out={}
    for tag,name in [('plain','lift-5000-840.json'),('free3','lift-5000-840-model-5000-free3.json')]:
        file=HERE/name;actual,kernel=modes(file,840);data=json.loads(file.read_bytes()).get('model');cols=[[arb(0)]*841 for i in range(4)]
        if data:
            assert F(data['multiplier'])==1;bb=list(map(ball,data['coefficients']));ss=list(map(ball,data['slope_coefficients']));assert len(bb)==len(ss)==39
            for k,(b,s) in enumerate(zip(bb,ss)):
                cols[0][k]+=b-s/2;cols[0][k+1]-=s;cols[0][abs(k-1)]-=s;cols[1][k]+=s
            cols[3][0]=ball(data['curvature']);assert cols[3][0]==1
        l1=[]
        for a,b,c in zip(actual,base,cols):l1.append(sum(abs(t-(b[k] if k<len(b) else 0)-kernel[k]*c[k]) for k,t in enumerate(a)).upper())
        eq=l1[0]+X*l1[1]+X**2*l1[2];ec=l1[3]
        v=F(json.loads((HERE/f'final-{tag}.json').read_bytes())['direct_budget']['full_residual_variance_upper']);cost=eq*ball(v).sqrt()+ec*ball(v)
        dec=lambda x:str(F(int((x*10**28).upper().ceil().unique_fmpz()),10**28))
        out[tag]=dict(q_coefficient_l1=[dec(a) for a in l1[:3]],q_uniform_upper=dec(eq),curve_uniform_upper=dec(ec),rounding_covariance_upper=dec(cost),certificate_sha256=hashlib.sha256(file.read_bytes()).hexdigest())
    (HERE/'correction-redteam.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))

if __name__=='__main__':main()
