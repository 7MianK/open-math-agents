"""Verify rational reconstruction independently on small boxes, and recheck the stored covers."""
from math import gcd,isqrt
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json
from lift import ROOT,convergents,forms,projected,solve
def coords(M,z,k):
    return {(x,y-k*x) for x,y in convergents(M,z) if 2*abs(x)*y<M and gcd(x,y)==1}
def main():
    runs=0
    for M in range(5,86):
        for k in (-2,-1,0,1,2):
            b=isqrt((M-1)//(2*(1+abs(k))))
            for z in range(M):
                got=coords(M,z,k)
                brute={(x,y) for x in range(-b,b+1) for y in range(-b,b+1)
                       if gcd(x,y)==1 and y+k*x>0 and (x-z*(y+k*x))%M==0}
                assert brute=={(x,y) for x,y in got if max(abs(x),abs(y))<=b}
                runs+=1
    data=[json.loads(x) for x in (ROOT/'lifts.jsonl').read_text().splitlines()]
    legit=[x for x in data if x['F'] not in (0,310385)]
    result=[]
    for x in data:
        case=json.loads((ROOT/('case-{}-{}-{}.json'.format(x['F'],x['U'],x['V']))).read_text())
        for r in x['lifts']:
            j=r['rep'];fs=forms(case,j)
            if 'empty' in r:
                p,e=r['empty'];assert not projected(fs,p,e);continue
            M=1;rr=[0];k=r['chart']
            for p in r['primes']:
                locals_={a*pow(b+k*a,-1,p)%p for a,b in projected(fs,p,1)}
                rr=[z+M*((h-z)*pow(M,-1,p)%p) for z in rr for h in locals_];M*=p
            assert M==r['modulus'] and len(rr)==r['roots']
            candidates=set()
            for zz in rr:
                for a,b in coords(M,zz,k):
                    if b<0:a,b=-a,-b
                    candidates.add((a,b))
            assert len(candidates)==r['candidates']
            hits=[]
            for a,b in sorted(candidates):
                q=solve(case,j,fs,a,b)
                if q:hits.append([a,b,q])
            assert hits==r['hits']
    positive=next(r for r in data if r['F']==0)
    assert positive['lifts'] and all(z['hits'][0][-1]==['1','44/5','117/5'] for z in positive['lifts'])
    remaining=[r for c in legit for r in c['lifts'] if 'empty' not in r]
    s=dict(stored_cases=len(data),small_signed_reconstruction_checks=runs,cohort=len(legit),
           excluded=sum(all('empty' in r for r in c['lifts']) for c in legit),
           remaining_covers=len(remaining),finite_directions=sum(r['candidates'] for r in remaining),
           min_parameter_bound=min(r['bound'] for r in remaining),max_parameter_bound=max(r['bound'] for r in remaining),
           legitimate_hits=sum(len(r['hits']) for r in remaining),control_recovered=True)
    print(s);(ROOT/'lift-audit.json').write_text(json.dumps(s,indent=2)+'\n')
if __name__=='__main__':main()
