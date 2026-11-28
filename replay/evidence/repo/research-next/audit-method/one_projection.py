"""Fit or replay a fixed low-degree approximation for the single −83 tail cut."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx

HERE = Path(__file__).resolve().parent
UPSTREAM = HERE.parents[1] / "research-ultra-1643"
sys.path.insert(0, str(UPSTREAM / "lower"))
import audit_linear_n120 as model
from nodiff_projection import optimal_projection


def inputs(work):
    scale, records, sources = model.certified650.load(work, 120)
    joined = model.read(UPSTREAM / "arithmetic/joined83-n120-d420-t2300-l5000.json")
    assert joined["source_sha256"] == sources
    assert (joined["rank"], joined["unresolved"], joined["T"], joined["L"]) == (121, 0, 2300, 5000)
    assert joined["every_cut_membership_agrees"] and joined["first_n_order_agrees_with_450"]
    for name,key in (("near-four83-120-0-844-0-2300-p650.json","four"),("mixed83-n120-d420-t2300-l5000-p650.json","mixed")):
        path = UPSTREAM / "arithmetic" / name
        assert model.sha(path) == joined[key + "_sha256"] and model.read(path)["unresolved"] == 0
    gammas = [arb(t, 1) / scale for t, *_ in records]
    amplitudes = [arb(weight)/3/(arb(1)/4+g*g).sqrt() for (_,weight,*_), g in zip(records,gammas)]
    head_height = max(g.upper() for g in gammas[:120])
    low, middle = {}, {}
    for g, a in zip(gammas[120:], amplitudes[120:]):
        top = 16 * int((g / 16).upper().ceil().unique_fmpz())
        assert top-16 < g < top and (g < 2300 or g > 2300)
        if g < 2300:
            second, fourth = low.get(top,(arb(0),arb(0)))
            low[top] = (second+a*a, fourth+a**4)
        else:
            ends = (max(2300,top-16), min(5000,top))
            assert ends[0] < g < ends[1]
            middle[ends] = middle.get(ends,arb(0)) + a*a
    def safe_degree(h):
        if h<=0: return -1
        d = int((arb(h)/head_height).lower().floor().unique_fmpz())
        assert d*head_height<h
        return min(d,422)
    weights = model.sector_weights((low,middle),5000,16,safe_degree)
    amp, gram = model.torus_gram(amplitudes[:120],422)
    shape = UPSTREAM/"lower/n120-d420-t2300-cap28.json"
    ref = model.read(UPSTREAM/"new-audit/n120-cap28-2300-v2.json")
    assert model.sha(shape)==ref["dependencies_sha256"][shape.name]
    polys = model.coefficients(model.read(shape)["sets"],amp,sum(s/2 for s,_ in low.values()))
    return gram,polys,weights


def score(weights,table,degrees,col):
    return sum(w*table[max((d for d in degrees if d<=k),default=-1)][col]
               for k,w in weights[col].items())


def search(gram,polys,weights):
    from itertools import product
    candidates = list(range(0,112,2))+[1,3,5]
    candidates.sort()
    table = optimal_projection(gram,polys,set(candidates)|{-1})
    # Propose a sparse menu of approximations by minimizing the estimated cost
    # at each possible menu length. Verification does not use floating point.
    menus=[]
    for col in range(4):
        suffix={d:sum(float(w) for k,w in weights[col].items() if k>=d) for d in candidates}
        energy={d:float(row[col]) for d,row in table.items()}
        original=sum(float(w) for w in weights[col].values())*energy[-1]
        previous={-1:(original,())}
        column=[(original,())]
        for size in range(1,7):
            level={}
            for d in candidates:
                choices=[(cost-(energy[old]-energy[d])*suffix[d],ds+(d,))
                         for old,(cost,ds) in previous.items() if old<d]
                if choices: level[d]=min(choices)
            column.append(min(level.values()))
            previous=level
        menus.append(column)
    choices=[]
    for choice in product(*menus):
        e=sum((4 if c==3 else 1)*v for c,(v,_) in enumerate(choice))
        if e<.131**2:
            ds=[vv for _,vv in choice]
            choices.append((sum(map(len,ds)),sum(sum(x) for x in ds),e,ds))
    if not choices: raise ValueError("no successful restricted projection")
    _,_,_,chosen=min(choices)
    energy=sum((4 if c==3 else 1)*score(weights,table,ds,c) for c,ds in enumerate(chosen))
    assert energy.sqrt()<arb("0.131")
    print("accepted degrees",chosen,"norm",energy.sqrt().str(12),flush=True)
    return chosen


def fit(gram,polys,degrees):
    coefficients = []
    for c,ds in enumerate(degrees):
        column = arb_mat([[x] for x in polys[c]])
        inner = gram*column
        fitted = {}
        for degree in ds:
            block=arb_mat([[gram[i,j] for j in range(degree+1)] for i in range(degree+1)])
            rhs=arb_mat([[inner[i,0]] for i in range(degree+1)])
            solution=block.solve(rhs)
            fitted[str(degree)]=[str(Fraction(solution[i,0].mid().str(160,radius=False))) for i in range(degree+1)]
        coefficients.append(fitted)
    return coefficients


def verify(gram,polys,weights,coefficients):
    assert len(coefficients)==4
    total = arb(0)
    for c,fitted in enumerate(coefficients):
        estimates={}
        for d,cs in [(-1,[]),*((int(k),v) for k,v in fitted.items())]:
            assert d+1==len(cs) and -1<=d<=422
            residual=polys[c].copy()
            for i,q in enumerate(map(Fraction,cs)):
                residual[i]-=arb(q.numerator)/q.denominator
            col=arb_mat([[v] for v in residual])
            estimates[d]=(col.transpose()*(gram*col))[0,0]
        charge=sum(w*min((e.upper() for d,e in estimates.items() if d<=k))
                   for k,w in weights[c].items())
        total+=(4 if c==3 else 1)*charge
    return total.sqrt().upper()


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--work",type=Path,default=(Path(__file__).resolve().parents[3] / "old-work"))
    cli.add_argument("--fit",action="store_true")
    args=cli.parse_args()
    ctx.prec=1900
    gram,polys,weights=inputs(args.work)
    file=HERE/"projection-witness.json"
    if args.fit:
        degrees=search(gram,polys,weights)
        coefficients=fit(gram,polys,degrees)
    else:
        coefficients=json.loads(file.read_text(encoding="utf-8"))
    value=verify(gram,polys,weights,coefficients)
    print("verified single-cut norm",value.str(15),flush=True)
    if args.fit:
        assert value < arb("0.131")
        file.write_text(json.dumps(coefficients,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
