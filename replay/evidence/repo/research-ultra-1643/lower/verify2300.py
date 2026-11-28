"""Assemble the completed T2300/n120/cap28 calculation without changing the T1500 proof."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
ROOT=PROJECT.parent
ARITH=PROJECT/'arithmetic'
DUAL=PROJECT/'dual'

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def load(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))

def interval(txt,tag):
    pairs=re.findall(re.escape(tag)+r' \[([^ ]+) \+/- ([^]]+)\]',txt)
    assert len(pairs)==1,tag
    center,error=map(Fraction,pairs[0])
    return center-error,center+error

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--numeric',type=Path,default=HERE/'n120-d420-t2300-cap28-linear.txt')
    parser.add_argument('--out',type=Path,default=HERE/'proof-n120-cap28-t2300-v1.json')
    args=parser.parse_args()
    base=HERE/'n120-d420-t2300-cap28.json'
    four=ARITH/'near-four83-120-0-844-0-2300-p650.json'
    mixed=ARITH/'mixed83-n120-d420-t2300-l5000-p650.json'
    joint=ARITH/'joined83-n120-d420-t2300-l5000.json'
    tail=PROJECT/'parent/variance-83-v1.json'
    offset=DUAL/'plain120t2300c28-result.json'
    certificate=DUAL/'plain120t2300c28.json'
    inp=DUAL/'lift83-n120-d420-t2300-cap28-d840-strips.json'
    direct=PROJECT/'new-audit/n120-cap28-2300-v1.json'
    coeff,fourth,third,binding,remote,gain,proof,grid,check=map(load,(base,four,mixed,joint,tail,offset,certificate,inp,direct))
    assert (coeff['n'],coeff['d'],coeff['T'],coeff['cap'],coeff['L'])==(120,420,2300,28,2400)
    assert (fourth['D'],fourth['core'],fourth['group2'],fourth['H'],fourth['T'],fourth['unresolved'],fourth['homogeneous_rank'])==(-83,120,0,844,2300,0,121)
    assert fourth['states']==fourth['primary_count']==2*fourth['external']**2+2*fourth['external']+1
    assert (third['D'],third['core'],third['H'],third['T'],third['L'],third['unresolved'])==(-83,120,842,2300,5000,0)
    assert (binding['D'],binding['core'],binding['degree'],binding['T'],binding['L'],binding['rank'],binding['unresolved'])==(-83,120,420,2300,5000,121,0)
    assert binding['first_n_order_agrees_with_450'] and binding['every_cut_membership_agrees']
    assert binding['four_sha256']==digest(four) and binding['mixed_sha256']==digest(mixed)
    assert binding['source_sha256']==fourth['source_sha256']==third['source_sha256']
    assert fourth['core_sha256']==third['core_sha256'] and fourth['dual_sha256']==third['dual_sha256']
    assert binding['small']==fourth['external']==third['small']
    assert binding['four_comparisons']==fourth['comparisons'] and third['half_states']==fourth['states']
    assert gain['base_sha256']==grid['source_sha256']==digest(base)
    assert gain['certificate_sha256']==digest(certificate) and gain['input_sha256']==proof['input_sha256']==digest(inp)
    assert (gain['n'],gain['T'],gain['degree'])==(120,2300,840)
    assert gain['zero_charge_degrees']==[-1]*3 and Fraction(gain['multiplier'])==1 and gain['offset_e24']>0
    assert (remote['D'],remote['status'],remote['height'])==(-83,'certified',10000)
    raw=args.numeric.read_bytes()
    txt=raw.decode('utf-16' if raw[:2] in (b'\xff\xfe',b'\xfe\xff') else 'utf-8-sig')
    assert f'certificate sha256 {digest(base)} core 120 degree 420 T 2300 L 5000' in txt
    assert 'coarse table disjoint zeros through 10000 44492 new chi/f 4459 7089' in txt
    var=Fraction(remote['variance_upper'])
    assert f'tail variance sha256 {digest(tail)} rational upper {var}' in txt
    gross=interval(txt,'gross')[0]
    linear=interval(txt,'combined linear penalty')[1]
    curvature=interval(txt,'generic paired curvature cost')[1]
    extra=Fraction(gain['offset_e24'],10**24)
    percentage=100*(gross-linear-curvature+extra)
    exact=int(percentage*10**12)
    shown=f'{exact//10**12}.{exact%10**12:012}'
    assert check['status']=='certified' and Fraction(check['percent_endpoint'])>=percentage
    for path in [base,four,mixed,tail,certificate,inp]:
        assert check['dependencies_sha256'][path.name]==digest(path)
    sources=[base,four,mixed,joint,tail,offset,certificate,inp,args.numeric,direct]
    ans=dict(discriminant=-83,core=120,degree=420,external_four_height=2300,upper_height=5000,
        lower_percent=shown,exact_lower_percent=str(percentage),gross_lower=str(gross),linear_upper=str(linear),
        curvature_upper=str(curvature),extra_gross_lower=str(extra),variance_over_10000_upper=str(var),
        independent_lower_percent=check['percent_decimal'],sha256={str(p.resolve().relative_to(ROOT)):digest(p) for p in sources})
    args.out.write_text(json.dumps(ans,indent=2)+'\n',encoding='utf-8')
    print('PASS primary lower percent >',shown,'direct lower percent >',check['percent_decimal'])
