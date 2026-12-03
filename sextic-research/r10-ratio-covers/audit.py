"""Independent replay: primitive charts of the actual three forms, including local sign choices."""
import json,sys
from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt
from collections import Counter
from sympy import primerange
from coupled import HERE,OLD,tworoot
from local_joint import local,records
from lift import projected,poly
from local_bad import sol

def unit_power(v,p,k):
    if v==0:return True
    i=0
    while v%p==0:i+=1;v//=p
    if i%k:return False
    if p==2 and k==2:return v%8==1
    if p==3 and k==3:return v%9 in (1,8)
    return pow(v%p,(p-1)//gcd(k,p-1),p)==1
def check_wit(fs,p,ans):
    typ,z,h,chart=ans
    assert typ=='point'
    x,y=(z,1) if chart=='finite' else (1,z)
    assert all(unit_power(poly(f,x,y),p,len(f)-1) for f in fs)
def local_replay():
    items=list(records());bad=json.loads((HERE/'local-bad.json').read_text());good=json.loads((HERE/'local-good.json').read_text())
    bad={tuple(t[:4]):{int(p):r for p,r in t[4].items()} for t in bad}
    good={tuple(t[:4]):{int(p):x for p,x in t[5].items()} for t in good if t[4] is None}
    badsmall={tuple(t[:4]):t[4] for t in json.loads((HERE/'local-small.json').read_text())}
    # The local-small classification is independently checked by exact finite enumeration.
    for r,j,fs in items:
        key=r['F'],r['U'],r['V'],j
        if key in badsmall:
            p=badsmall[key];power=1
            # Normalized forms multiplied by global perfect powers give an equivalent test.
            while projected(fs,p,power):power+=1
            print('uniform modulus',key,p,power,flush=True)
            continue
        other=bad[key];small=good[key]
        for p in (2,3):check_wit(fs,p,local(fs,p))
        for p,w in other.items():check_wit(fs,p,w)
        for p,x in small.items():
            u,v=(1,0) if x==-1 else (x,1)
            for f in fs:
                z=poly(f,u,v)%p
                assert not z or pow(z,(p-1)//gcd(p-1,len(f)-1),p)==1
        assert set(primerange(5,3137))<=(set(small)|set(other))
    print('full joint local counts',len(badsmall),len(good))
def direct(r,j,fs,p,cs):
    n,H,d=r['N'],r['H'],r['D'];h=isqrt(H//d);a,b,t=r['reps'][j]
    assert (6*n*H)%p
    roots={}
    for z in range(p):roots.setdefault(pow(z,3,p),[]).append(z)
    squares={z*z%p for z in range(p)}
    # If beta has no integral unit reduction this prime supplied no beta-class restriction.
    if (t*(a*a+d*b*b))%p==0:
        sixth={n*pow(z,6,p)%p for z in range(p)}
        vv={z for z in range(p) if (pow(z,6,p)+H)%p in sixth}
        if 1 in sixth:vv.add(None)
    else:
        vv=set()
        for x,y in [(z,1) for z in range(p)]+[(1,0)]:
            R,I,Z=[poly(f,x,y)%p for f in fs]
            if Z not in squares or R not in roots or I not in roots:continue
            for rr in roots[R]:
                for ii in roots[I]:
                    assert rr or ii
                    vv.add(h*rr*pow(ii,-1,p)%p if ii else None)
    bs=[tworoot.local_basis(c,p) for c in cs]
    assert all(z is not None for z in bs)
    labels=[{} for i in range(2)]
    for i in range(2):
        for m,s in enumerate(bs[i][0]):labels[i].setdefault(s,[]).append(m)
    out=set()
    for v in vv:
        points=(None,0) if v is None else ((n*v*v%p),(None if v==0 else n*H*pow(v,-2,p)%p))
        s,t=[tworoot.signature(q,bs[i][1],cs[i]['model'],p) for i,q in enumerate(points)]
        out.update((a,b) for a in labels[0].get(s,[]) for b in labels[1].get(t,[]))
    return out
def coupled_replay():
    from lift import forms
    cnt=0
    for fn in sorted(HERE.glob('coupled-*.json')):
        data=json.loads(fn.read_text());cs=data['curves'];f,u,v=data['key']
        r=json.loads((OLD/f'case-{f}-{u}-{v}.json').read_text())
        for c in cs:tworoot.check_polynomials(c['model'],c['covers'])
        allstates={(m,n) for m in range(2**len(cs[0]['covers'])) for n in range(2**len(cs[1]['covers']))}
        states={j:allstates.copy() for j in data['js']}
        for p,changed in data['cuts']:
            for j,expected in changed.items():
                j=int(j);states[j]&=direct(r,j,forms(r,j),p,cs)
                assert states[j]==set(map(tuple,expected)),(f,u,v,j,p)
        assert all(not s for s in states.values());cnt+=len(states)
    print('direct three-form replay eliminated',cnt,'representatives',flush=True)
if __name__=='__main__':
    if len(sys.argv)>1: local_replay()
    else: coupled_replay()
