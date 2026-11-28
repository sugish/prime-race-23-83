"""Load the complete pair of 650-decimal tables and verify core membership exactly."""
import hashlib
import json
import math
from pathlib import Path


HERE=Path(__file__).resolve().parent


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(work,core_size):
    Q=10**650;ratio=10**200
    combined=[];sources={}
    for family,m,n in [('chi',1,8035),('f',2,12555)]:
        root=HERE/f'roots83-{family}-5000-p650.json'
        cert=HERE/f'refine83-{family}-5000.json'
        obs=json.loads(root.read_text());info=json.loads(cert.read_text())
        assert (info['D'],info['family'],info['height'],info['count'],info['digits'])==(-83,family,5000,n,650)
        assert info['table_sha256']==digest(root) and info['left_signs_alternate']
        assert info['verifier_sha256']==digest(HERE/'refine650.py')
        assert obs['scale']==Q and obs['radius']==1 and len(obs['ticks'])==n
        sources[family]=digest(root)
        oldp=work/'race-three-lower'/f'roots83-{family}-2400-p450.json'
        extp=HERE.parents[1]/('research-new-transfer/roots83-chi-5000-p450.json' if family=='chi' else 'research-new-window/roots83-f-2400-5000-p450.json')
        assert info['source_sha256']=={p.name:digest(p) for p in (oldp,extp)}
        prefix=json.loads(oldp.read_text());extension=json.loads(extp.read_text())
        assert prefix['scale']==extension['scale']==10**450 and prefix['radius']==extension['radius']==1
        if family=='chi':
            assert extension['ticks'][:len(prefix['ticks'])]==prefix['ticks']
            old=extension['ticks']
        else:
            old=prefix['ticks']+extension['ticks']
        ticks=obs['ticks'];assert len(old)==len(ticks)
        assert all(abs(t-ratio*u)+1<=ratio for t,u in zip(ticks,old))
        assert all(1<t<5000*Q-1 for t in ticks)
        for t in ticks:
            y=t/Q
            combined.append((t,m,y,m/(3*math.hypot(.5,y))))
    by_height=sorted(r[0] for r in combined)
    assert all(x+2<y for x,y in zip(by_height,by_height[1:]))
    combined.sort(key=lambda r:-r[3]);core=combined[:core_size]
    # For a frequency interval (t±1)/Q the reciprocal squared amplitude
    # without its constant 9/(4Q²) lies in [(Q²+4(t−1)²)/m², ...].
    # Since m=1,2, multiply all endpoints by 4 to compare integers.
    inner=max((4//(m*m))*(Q*Q+4*(t+1)**2) for t,m,*_ in core)
    outer=min((4//(m*m))*(Q*Q+4*(t-1)**2) for t,m,*_ in combined[core_size:])
    assert inner<outer
    return Q,combined,sources
