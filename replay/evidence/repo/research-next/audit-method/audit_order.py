"""Recompute coarse one-cut bounds and test the two relevant boundary cases."""
import argparse
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
import json
from math import ceil
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1] / "research-ultra-1643"


def read(path):
    return json.loads(path.read_bytes(),parse_float=Decimal)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def high_variance(d):
    path=PROJECT/f"parent/extension/variance-{d}-b20-raw40000.json"
    v=read(path)
    assert (v["D"],v["status"],v["height"],v["pair_upper_cutoff"])==(-d,"certified",10000,40000)
    for name,code in v["dependencies_sha256"].items():
        assert digest(PROJECT.parent/name)==code
    for item in v["detector_evidence"]:
        data=(PROJECT.parent/item["path"]).read_bytes()
        lines=data.decode("utf-16" if data[:2] in (b"\xff\xfe",b"\xfe\xff") else "utf-8-sig").splitlines()
        assert all(s in lines for s in item["records"])
    p=F(v["prime_detector_upper"])-F(v["positive_pair_gain_lower"])
    assert 0<p<=F(v["variance_upper"])
    return F(v["variance_upper"])


def intermediate(work,anchor):
    combined=[]
    scale=10**36
    units=0
    populations={}
    for tag,m in (("chi",1),("f",2)):
        f=work/"race-three-high"/f"certified83-{tag}-10000.json"
        n=work/"race-three-high"/f"high83-{tag}-10000.json"
        for p in (f,n):
            assert digest(p)==anchor["dependencies_sha256"][p.name]
        zeros=read(f)
        radius=F(zeros["radius"])+F(2,10**13)
        boxes=[(F(x)-radius,F(x)+radius) for x in zeros["positive_zeros"]]
        assert all(0<l and (u<10000 or 10000<l) for l,u in boxes)
        selected=[(l,u) for l,u in boxes if u<10000]
        assert read(n)["counts"]["10000"]==[len(selected)]*2
        combined.extend(selected)
        count=0
        for l,u in selected:
            assert u<5000 or l>5000
            if l>5000:
                units+=ceil(F(m*m*scale,18)/(F(1,4)+l*l))
                count+=1
        populations[tag]=count
    combined.sort()
    assert all(u<next_l for (_,u),(next_l,_) in zip(combined,combined[1:]))
    return F(units,scale),populations


def boundary_tests():
    # Positive-measure ties. The strict negative set may under-cover the complement.
    e=[-1,0,1]
    assert sum(x>0 for x in e)==1 < len(e)-sum(x<0 for x in e)
    assert all((x>0)<=1-(x<0) for x in e)
    for n in (10,100,1000):
        perturbed=[F(x)+F(1,n) for x in e]
        assert sum((a-b)**2 for a,b in zip(perturbed,e))/3==F(1,n*n)
        assert sum(x>0 for x in perturbed)==2
    # Same-frequency roots in two families must be grouped before squaring.
    den=18*(F(1,4)+1)
    true=F((1+2)**2,den)
    separate=F(1**2+2**2,den)
    assert true==F(2,5) and separate==F(2,9)<true
    # A zero-frequency term at frequency shift 2 is entirely above cutoff 1.
    true_energy=int(abs(0+2)>1)
    invalid=(int(abs(0)>1-2)+int(abs(0)>1+2))/2
    assert true_energy==1 and invalid==.5


def run(work,sparse):
    boundary_tests()
    up=read(PROJECT/"upper/projection-redteam-T10000-v2.json")
    cap=read(PROJECT/"height/final-T10000-L10000-v2.json")
    bound=read(PROJECT/"new-audit/n120-cap28-2300-v2.json")
    for p,sha in up["dependencies_sha256"].items():
        assert digest(PROJECT.parent/p)==sha
    assert up["status"]==cap["status"]==bound["status"]=="certified"
    assert (up["D"],up["T"],up["L"],up["middle_wave_count"],up["quartic_degree"])==(-23,10000,10000,0,1010)
    assert up["signed_projection_guard"]=="full energy for every carrier bucket with upper endpoint above 10000"
    assert F(up["cb_energy_upper"])==0 and F(up["q_energy_upper"])<=F(".05")**2
    assert F(up["quartic_lower"])>F(".96263") and F(cap["curvature_upper"])<F("20.57")
    assert F(up["curvature_charge_upper"])>=F(cap["curvature_upper"])*F(cap["variance_upper"])
    v23=high_variance(23)
    assert v23<F(".000103")<F(".01015")**2 and v23<F(cap["variance_upper"])
    eps=F(".000001")
    assert 0<=F(up["coefficient_rounding_charge_upper"])<eps
    upper=1-F(".96263")+F(".05")*F(".01015")+F("20.57")*F(".000103")+eps

    assert (bound["discriminant"],bound["core"],bound["T"],bound["degree"])==(-83,120,2300,840)
    lifted=PROJECT/"lower/replay-n120-t2300-primary/plain120t2300c28.json"
    assert digest(lifted)==bound["dependencies_sha256"][lifted.name] and read(lifted)["model"] is None
    assert F(bound["added_curvature_upper"])==0 and 0<=F(bound["rounding_upper"])<eps
    gross=F(bound["direct_quartic_lower"])-F(bound["diagonal_upper"])
    assert gross>F(".04447") and F(bound["effective_curvature_upper"])<F("14.01")
    band,population=intermediate(work,bound)
    far=high_variance(83)
    assert far<F(bound["far_variance_upper"])
    variance=band+far
    assert variance<F(".000188")<F(".01372")**2
    if sparse:
        import one_projection as proj
        from flint import ctx,arb
        ctx.prec=1900
        gram,polys,weights=proj.inputs(work)
        witness=read(HERE/"projection-witness.json")
        calculated=proj.verify(gram,polys,weights,witness)
        assert calculated<arb(".130")
        n=F(".130")
    else:
        saved=read(PROJECT/"fourier/backup-order.ldl.json")
        assert saved["direct_non_linear_terms_sha256"]==digest(PROJECT/"new-audit/n120-cap28-2300-v2.json")
        assert saved["cuts"][0]==5000 and F(saved["combined_norms_upper"][0])<F(".110")
        n=F(".110")
    lower=F(".04447")-F("14.01")*F(".000188")-n*F(".01372")-eps
    assert upper<F(1,25)<lower
    return dict(
        input_route="fixed sparse polynomial" if sparse else "saved cut at 5000",
        strict_separator=str(F(1,25)),upper23=str(upper),lower83=str(lower),
        gap_percentage_points=str(100*(lower-upper)),population5000_10000=population,
        variance5000_10000_upper=str(band),variance_above10000_upper=[str(v23),str(far)],
        negative_controls=["threshold_atom","grouped_multiplicity","shifted_constant"],
    )


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--work",type=Path,default=(Path(__file__).resolve().parents[3] / "old-work"))
    parser.add_argument("--sparse",action="store_true")
    args=parser.parse_args()
    print(json.dumps(run(args.work,args.sparse),indent=2))
