"""Reprice frozen T2300/n120/cap28 coefficients with a certified remote variance."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

from verify2300 import HERE,PROJECT,ROOT,digest,load,interval
from tail_variance import read_variance

BASE=HERE/'n120-d420-t2300-cap28.json'
FROZEN=HERE/'proof-n120-cap28-t2300-v1.json'
ORIGINAL=HERE/'n120-d420-t2300-cap28-linear.txt'
V1=PROJECT/'parent/variance-83-v1.json'

def read_log(p):
    raw=p.read_bytes()
    return raw.decode('utf-16' if raw[:2] in (b'\xff\xfe',b'\xfe\xff') else 'utf-8-sig')

def validate_variance(path):
    value,sha=read_variance(path)
    variance=load(path)
    assert len(variance['detector_evidence'])==2
    for row in variance['detector_evidence']:
        lines=read_log(ROOT/row['path']).splitlines()
        assert row['records'] and all(s in lines for s in row['records'])
    for name,expected in variance['dependencies_sha256'].items():
        assert digest(ROOT/name)==expected,name
    return value,sha,variance['bandwidth']

def register(args):
    path=args.tail.resolve();out=args.out.resolve()
    assert out!=FROZEN and out.is_relative_to(HERE) and __debug__
    base=load(FROZEN)
    for source,v in base['sha256'].items():
        assert digest(ROOT/source.replace('\\','/'))==v,source
    assert (base['discriminant'],base['core'],base['degree'],base['external_four_height'],base['upper_height'])==(-83,120,420,2300,5000)
    v1,v1sha,_=validate_variance(V1)
    new,tailsha,band=validate_variance(path)
    assert new<=v1==Fraction(base['variance_over_10000_upper'])
    old=read_log(ORIGINAL)
    assert f'tail variance sha256 {v1sha} rational upper {v1}' in old
    gross=Fraction(base['gross_lower']);extra=Fraction(base['extra_gross_lower'])
    oldlinear=Fraction(base['linear_upper']);oldcurvature=Fraction(base['curvature_upper'])
    assert interval(old,'gross')[0]==gross and interval(old,'combined linear penalty')[1]==oldlinear
    assert interval(old,'generic paired curvature cost')[1]==oldcurvature
    Klo,Khi=interval(old,'paired curvature')
    assert 0<Klo<=Khi
    # In the quick path the same K multiplied the same enclosed finite
    # variance in the old computation. Removing K_lo*(V1-V2) is outward.
    linear=oldlinear
    curvature=oldcurvature-Klo*(v1-new)
    mode='keep fixed v1 linear upper; subtract K_lower times variance improvement'
    files=[FROZEN,BASE,ORIGINAL,V1,path,Path(__file__).resolve()]
    numeric=args.numeric
    if args.replay:
        numeric=out.with_name(out.stem+'-linear.txt')
        with numeric.open('w',encoding='utf-8') as log:
            subprocess.run([sys.executable,'-B',str(HERE/'linear.py'),str(args.replay.resolve()),
                            str(BASE),'--tail',str(path)],stdout=log,check=True)
    if numeric:
        numeric=numeric.resolve()
        txt=read_log(numeric)
        assert f'tail variance sha256 {tailsha} rational upper {new}' in txt
        assert f'certificate sha256 {digest(BASE)} core 120 degree 420 T 2300 L 5000' in txt
        assert 'coarse table disjoint zeros through 10000 44492 new chi/f 4459 7089' in txt
        oldcuts=[s for s in old.splitlines() if s.startswith('cut ')]
        assert len(oldcuts)==50 and oldcuts==[s for s in txt.splitlines() if s.startswith('cut ')]
        assert interval(txt,'gross')[0]==gross and interval(txt,'paired curvature')==(Klo,Khi)
        linear=min(linear,interval(txt,'combined linear penalty')[1])
        curvature=min(curvature,interval(txt,'generic paired curvature cost')[1])
        files.append(numeric)
        mode='replayed bandwise linear and curvature prices with certified remote variance'
    assert 0<linear<=oldlinear and 0<curvature<=oldcurvature
    answer=100*(gross+extra-linear-curvature)
    if new==v1:assert answer==Fraction(base['exact_lower_percent'])
    val=int(answer*10**12)
    shown=f'{val//10**12}.{val%10**12:012}'
    result=dict(discriminant=-83,core=120,degree=420,external_four_height=2300,upper_height=5000,
                status='certified',lower_percent=shown,exact_lower_percent=str(answer),
                gross_lower=str(gross),extra_gross_lower=str(extra),linear_upper=str(linear),
                curvature_upper=str(curvature),variance_over_10000_upper=str(new),bandwidth=band,
                method=mode,frozen_v1_sha256=digest(FROZEN),variance_sha256=tailsha,
                finite_relation_degree_bounds=[844,842],sha256={p.relative_to(ROOT).as_posix():digest(p) for p in files})
    encoded=json.dumps(result,indent=2)+'\n'
    if out.exists():assert load(out)==result,'existing certificate differs'
    else:
        with out.open('x',encoding='utf-8',newline='\n') as f:f.write(encoded)
    print('PASS original D=-83 lower percent >',shown,'band',band,'T=2300',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tail',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    group=p.add_mutually_exclusive_group()
    group.add_argument('--numeric',type=Path,help='already replayed full linear log with the same new tail')
    group.add_argument('--replay',type=Path,metavar='OLD_WORK',help='regenerate the full linear log from the fixed coefficient file')
    register(p.parse_args())
