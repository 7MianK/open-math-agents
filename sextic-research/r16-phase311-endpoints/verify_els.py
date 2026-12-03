"""Verify the local curves and reproduce the simultaneous global squareclass failures."""
from math import gcd,prod
from pathlib import Path
import json,shutil,subprocess,sys
from sympy import primerange
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'r16-phase311'))
from squareclasses import valid
GP=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
def run():
    rows=json.loads((ROOT/'els-certificates.json').read_text())
    primes={int(p) for r in rows for f in r['factors'] for p in f}
    command='print(apply(isprime,'+str(sorted(primes))+'))\n'
    r=subprocess.run([GP,'-fq'],input=command,text=True,capture_output=True,check=True)
    assert not r.stderr and json.loads(r.stdout)==[1]*len(primes)
    stats=[]
    for entry in rows:
        f,c=entry['F'],entry['C'];s=f*f+c*c;k=c*c*(f**4+f*f*c*c+c**4);m=2*s;N=f**6-2*c**6
        assert gcd(f,c)==1 and c%84==0 and s**3> N and 9*N>s**3
        assert [prod(int(p)**e for p,e in fs.items()) for fs in entry['factors']]==list(map(abs,(s,k,m**3-27*k,s**3-4*k)))
        expected=set(map(int,primerange(2,2600)))|{int(p) for fs in entry['factors'] for p in fs}
        assert set(map(int,entry['places']))==expected and not entry['open']
        tally={}
        for pp,w in entry['places'].items():
            p=int(pp);tag=w[0];tally[tag]=tally.get(tag,0)+1
            if tag=='near-C':assert c%p==0 and f%p
            elif tag=='infinity':assert p%4==1 and s%p and w[1]**2%p==s%p
            else:
                assert tag=='affine';a,b,e=w[1:]
                assert (a*a+b*b+e*e-s)%p==0 and (a**6+b**6+e**6-N)%p==0
                assert len({pow(x,4,p) for x in (a,b,e) if x%p})>=2 and p>3
        n,fail,remain=valid(f,c,list(primerange(5,100)))
        assert not remain and fail
        stats.append(dict(F=f,C=c,local=tally,initial_squareclass_triples=n,last_obstruction=int(fail)))
    return stats
if __name__=='__main__':print(json.dumps(run(),indent=2))
