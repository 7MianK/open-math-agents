"""Check every sign with explicit projective congruences or roots of both original equations."""
from pathlib import Path
from fractions import Fraction
from functools import cache
import json

HERE=Path(__file__).resolve().parent
N=131944506981915861938433

def root(q,e,p,precision):
    q=Fraction(q);v=0
    while q.numerator%p==0:q/=p;v+=1
    while q.denominator%p==0:q*=p;v-=1
    assert v>=0 and v%e==0
    current=list(range(1,p));m=p
    while m < p**precision:
        n=m*p;want=q.numerator*pow(q.denominator,-1,n)%n
        current=[x+d*m for x in current for d in range(p) if pow(x+d*m,e,n)==want];m=n
        assert current
    return min(current)*p**(v//e)%(p**precision)

@cache
def powers(p,m):
    cubes={pow(i,3,m) for i in range(m)}
    sixth={N*pow(i,6,m)%m for i in range(m)}
    return cubes,sixth

def obstruction(a,b,p):
    m={2:512,7:2401}[p];cubes,sixth=powers(p,m)
    # If N is a unit and p=2 or 7, the sextic equation permits exactly one
    # unit among x,y,z, detected modulo 8 or 7. By symmetry normalize z or x.
    small=[i for i in cubes if i%p==0]
    for s in small:
        for t in small:
            if (1+s*s+t*t)%m not in sixth:continue
            if (b*(s+t)-a)%m==0 or (b*(1+s)-a*t)%m==0:return False
    return True

def main():
    rows=[json.loads(r) for r in (HERE/'certificates.jsonl').read_text().splitlines()];cnt=[0,0];out=[]
    for row in rows:
        a,b=row['a'],row['b'];line=dict(a=a,b=b,local={})
        for ps,w in row['local'].items():
            p=int(ps);precision=18;m=p**precision
            if not isinstance(w,dict):assert obstruction(a,b,p);cnt[1]+=1;continue
            z0=root(w['cube'],3,p,precision);w0=root(w['sixth'],6,p,precision)
            if w['chart']=='z=1':x,y,z=w['fixed'],z0,1
            else:x,y,z=1,w['fixed'],z0
            assert min(x,y,z,w0)>0 and (b*(x**3+y**3)-a*z**3)%m==(x**6+y**6+z**6-N*w0**6)%m==0
            line['local'][ps]=[m,x,y,z,w0];cnt[0]+=1
        out.append(line)
    (HERE/'raw-roots.jsonl').write_text(''.join(json.dumps(x,separators=(',',':'))+'\n' for x in out));print('Confirmed raw joint roots to 18 digits:',cnt[0]);print('Confirmed empty primitive projective charts modulo 512 or 2401:',cnt[1]);print('Rows:',len(rows))
if __name__=='__main__':main()
