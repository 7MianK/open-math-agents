"""Plain-integer certificate for the global obstruction and signed ideal-class controls."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent
M=4097
D=877**6-M*42**6
PS=(37,733,853,19666241317)
CONTROL=(11347**6+M*2190**6)//19**6
PCS=(103,463,1152824477881)


def prime(n):
    return n>=2 and all(n%p for p in range(2,isqrt(n)+1))


def reduced_forms(disc):
    # Every proper ideal class of the maximal imaginary quadratic order has
    # exactly one reduced primitive positive form with these tie conventions.
    forms=[]
    for a in range(1,isqrt(abs(disc)//3)+1):
        for b in range(-a,a+1):
            c,r=divmod(b*b-disc,4*a)
            if r or c<a or gcd(gcd(a,b),c)!=1:continue
            if (abs(b)==a or a==c) and b<0:continue
            forms.append((a,b,c))
    return forms


def orient(a,b,ps):
    assert all(gcd(a*b,p)==1 for p in ps)
    return tuple(-a*pow(b,-1,p)%p for p in ps)


def bad(a,b,ps):
    return [p for p in ps if any(pow(x,(p-1)//gcd(3,p-1),p)!=1 for x in (a,b))]


def mul(z,w):
    return z[0]*w[0]-M*z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def power(z,e):
    out=(1,0)
    for _ in range(e):out=mul(out,z)
    return out


def run(compact_only=False):
    assert M==17*241 and all(map(prime,(17,241)+PS+PCS))
    assert M%4==1 and prod(PS)==D and prod(PCS)==CONTROL
    forms=reduced_forms(-4*M)
    assert len(forms)==32
    small=[]
    all_dirs=set()
    for i,(a,b) in enumerate(map(json.loads,(ROOT/'compact.jsonl').read_text().splitlines())):
        assert a*a+M*b*b==D**4
        o=orient(a,b,PS)
        assert all((r*r+M)%p==0 for r,p in zip(o,PS))
        for row in (o,tuple(-r%p for r,p in zip(o,PS))):
            assert row not in all_dirs
            all_dirs.add(row)
        no=[p for p in (37,733) if pow(a,(p-1)//3,p)!=1]
        assert no
        small.append(dict(row=i,orientation=list(o),obstruction=no[0],residue=pow(a,(no[0]-1)//3,no[0])))
    assert len(all_dirs)==16
    if compact_only:
        return dict(class_number=len(forms),reduced_forms=forms,compact=small)
    rows=list(map(json.loads,(ROOT/'classes.jsonl').read_text().splitlines()))
    totals={};win=[]
    for target,ps in ((D,PS),(CONTROL,PCS)):
        ideals={(r[2],tuple(r[3])) for r in rows if r[:2]==['I',target]}
        twists=[r for r in rows if r[:2]==['G',target]]
        expected={(i,a,b) for i,c in ideals for a in range(16) for b in range(2) if (6*a+c[0])%16==0 and (6*b+c[1])%2==0}
        assert expected=={(i,a,b) for _,_,i,a,b,*_ in twists}
        assert len(ideals)==2**len(ps)
        cnt=Counter()
        for _,_,i,a,b,x,y,nj in twists:
            assert x*x+M*y*y==target*nj**6 and gcd(nj,target)==1
            o=orient(x,y,ps)
            assert all((r*r+M)%p==0 for r,p in zip(o,ps))
            obs=bad(x,y,ps)
            if target==D:assert 37 in obs or 733 in obs
            cnt[obs[0] if obs else 0]+=2
        totals[target]=dict(signed=2*len(twists),support_sieve=dict(cnt))
    for tag,target,i,a,b,sign,z0,z1 in (r for r in rows if r[0]=='root'):
        _,_,_,_,_,g,h,nj=next(r for r in rows if r[:5]==['G',target,i,a,b])
        assert mul((sign*g,sign*h),power((Fraction(z0),Fraction(z1)),6))==(11347**3,2190**3)
        assert not bad(g,h,PCS)
        win.append(dict(mask=i,ideal_root=[a,b],unit=sign,z=[z0,z1]))
    assert len(win)==1 and 11347**6+M*2190**6==CONTROL*19**6
    return dict(class_number=len(forms),reduced_forms=forms,compact=small,full=totals,positive_control=win)


if __name__=='__main__':
    import sys
    print(json.dumps(run('--compact' in sys.argv),indent=2))
