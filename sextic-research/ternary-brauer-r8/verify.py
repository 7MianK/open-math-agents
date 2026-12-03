"""Check prime factorisations and all three quaternion evaluations on every seed."""
import json
import math
import os
from pathlib import Path
import subprocess

here=Path(__file__).resolve().parent

def rows(name):
    return [json.loads(line) for line in (here / name).read_text().splitlines()]

def main():
    source=rows('seeds.jsonl')
    factors=rows('factors.jsonl')
    symbols=rows('masks.jsonl')
    assert len(source)==len(factors)==len(symbols)==437
    needed=set()
    for (F,A,B),(n,ps,exps),(N,p,points) in zip(source,factors,symbols):
        assert A+B==F and math.gcd(A,B)==1 and N==n
        assert 42**6*N==F**6-A**6-B**6
        assert sorted(set(ps))==ps and all(e>0 for e in exps)
        assert math.prod(q**e for q,e in zip(ps,exps))==N
        assert any(q>7 and math.gcd(e,6)==1 for q,e in zip(ps,exps))
        assert math.isqrt(N)**2!=N and 3*math.isqrt(N//3)**2!=N
        assert p>3 and p in ps and exps[ps.index(p)]%2==1
        needed.update(ps)
        assert len(points)==8
        for mask,(y,z) in enumerate(points):
            assert 0<y<p and 0<z<p and (1+y**6+z**6)%p==0
            arguments=(y*y+z*z,1+z*z,1+y*y)
            values=[pow(a,(p-1)//2,p) for a in arguments]
            assert all(v in (1,p-1) for v in values)
            assert mask==sum((v==p-1)<<j for j,v in enumerate(values))
    # isprime is PARI's proving primality test.
    gpcode='ps='+str(sorted(needed))+';\nprint(sum(i=1,#ps,isprime(ps[i])));\n'
    cp=subprocess.run([os.getenv('GP','gp'),'-q','-f'],input=gpcode,text=True,
                      check=True,capture_output=True)
    assert not cp.stderr and cp.stdout.strip()==str(len(needed)),(cp.stdout,cp.stderr)
    print(len(source),'seeds and',len(needed),'distinct proven prime divisors')
    print(8*len(symbols),'affine smooth residue points; all eight sign masks for each seed')
    print('first tuple',source[0],'N and certifying prime',symbols[0][:2])
    print('first residue points (y,z) for x=1, masks 0 through 7',symbols[0][2])

if __name__=='__main__':main()
