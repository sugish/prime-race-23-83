"""Audit the T=L=10000 frozen quartic with a real three-coordinate projection."""
import hashlib
import inspect
import json
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx
from baseline import HERE, ROOT, HEIGHT, ceil_percent
import projection_redteam as simple
import correction_redteam as dft


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lifted_simple_projection():
    source = inspect.getsource(simple.main)
    assert sha(Path(simple.__file__)) == '134e6f51175ab483088cdbbd0ae4049ed1de7bf2d377b2ea8e388613d0844c6d'
    def replace(before, after):
        nonlocal source
        assert source.count(before) == 1
        source = source.replace(before, after)

    replace("if t<5000];middle=", "if t<10000];middle=")
    replace("if t>5000];assert (len(small),len(middle))==(18469,21858)", "if t>10000];assert (len(small),len(middle))==(40327,0)")
    replace("assert 0<=lo<=hi<=10000", "assert 0<=lo<=hi\n        if hi>10000:return es[0]")
    replace("ec=sum(a*a/4*(loss(es[3],10000-t)+loss(es[3],10000+t)) for a,t in middle)", "ec=arb(0)")
    # Only the formal frequency moments, bucket ledger and the v2 far variance
    # belong to the method. The 5000-only writer and comparison are bypassed.
    prefix, _ = source.split("    ref=F(json.loads(")
    assert prefix.count("final-T5000-L10000-v1.json")==1
    prefix = prefix.replace("final-T5000-L10000-v1.json", "final-T10000-L10000-v2.json")
    source = prefix + "    return record\n"
    scope = dict(simple.__dict__)
    exec(compile(source, "<audited simple T=10000 projection>", 'exec'), scope)
    return scope['main']()


def main():
    import sys
    sys.argv = [sys.argv[0], '--basis-order', '2']
    data = lifted_simple_projection()
    assert (data['bucket'],data['small_wave_count'],data['middle_wave_count']) == (20,40327,0)
    assert F(data['cb_energy_upper']) == 0
    assert F(data['triangle_correlation_upper']) == F(data['disjoint_correlation_upper'])
    base = ROOT/'research-new-moment/wide23-420-mix603.json'
    cert = HERE/'lift-10000-1010.json'
    anchor = HERE/'final-T10000-d1010-plain-v2.json'
    status = json.loads(anchor.read_bytes())
    assert status['original_amplitudes'] and status['signed_projection_guard'] and status['head_degree_checked']==1014
    assert all(sha(ROOT/name)==digest for name,digest in status['dependencies_sha256'].items())
    ctx.prec = 350
    older,_ = dft.modes(base,420)
    newer,_ = dft.modes(cert,1010)
    assert len(newer[0])==1011 and len(older[0])==421
    err = [sum(abs(v-(previous[k] if k<len(previous) else arb(0))) for k,v in enumerate(current)).upper() for current,previous in zip(newer,older)]
    support = arb(11736)/1000
    variance = dft.ball(status['variance_upper'])
    charge = (err[0]+support*err[1]+support**2*err[2])*variance.sqrt()+err[3]*variance
    charge = simple.boundstr(charge)
    direct = 1-F(status['new_quartic_lower'])+charge+F(data['triangle_correlation_upper'])+F(status['curvature_upper'])
    assert direct > F(status['normalized_density_upper'])
    data.update(status='certified', D=-23,T=10000,L=10000,head_waves=80,head_degree_checked=1014,quartic_degree=1010,original_amplitudes=True,reference_quartic=cert.name,signed_projection_guard='full energy for every carrier bucket with upper endpoint above 10000',coefficient_rounding_charge_upper=str(charge),curvature_charge_upper=status['curvature_upper'],quartic_lower=status['new_quartic_lower'],probability_upper=str(direct),percent_upper=ceil_percent(direct))
    deps = [Path(simple.__file__),Path(dft.__file__),Path(__file__),base,cert,anchor,HEIGHT/'final-T10000-L10000-v2.json',HEIGHT/'native-certified-10000.json']
    data['dependencies_sha256']={p.relative_to(ROOT).as_posix():sha(p) for p in deps}
    out=HERE/'projection-redteam-T10000-v2.json'
    out.write_text(json.dumps(data,indent=2)+'\n')
    print(data['percent_upper'],data['triangle_correlation_upper'],data['coefficient_rounding_charge_upper'],sha(out))


if __name__=='__main__':
    main()
