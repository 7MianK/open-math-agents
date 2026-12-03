"""Screen the freely varying seeds that survived the independent quadratic-element descent."""
import sys,json,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations_with_replacement

H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent))
from sieve import run,GP
from ramified import prime
from check_deep import quartic_identity
from verify import finite

def inputs():
    rdir=H.parent.parent/'r11-free-reverse'
    ans=[]
    for prefix in ('free-100k','free-400k'):
        vals=[json.loads(l) for l in (rdir/(prefix+'-elements.jsonl')).read_text().splitlines()]
        ans.extend((row['Q'],row['N']) for row in vals if row['remaining'])
    return ans

def gp(expr):
    prog=subprocess.run([GP,'-fq','-s','192M'],input=expr+'\n',text=True,capture_output=True)
    assert not prog.stderr,prog.stderr
    return list(map(json.loads,prog.stdout.splitlines()))
def search(pair):
    Q,n=pair;F,A,B=Q
    R=(F**6-A**6-B**6)//42**6
    assert (F**6-A**6-B**6)==R*42**6
    ratio=R//n
    assert R==n*ratio and gp(f'print(ispower({ratio},6));')[0]
    r=run(1,1,n,300)
    quartic_identity(r)
    for rec in r['used']:finite(r,json.loads(json.dumps(rec)))
    fac=gp(f'D=factor({n});print(Mat(D)[,1]~);print(Mat(D)[,2]~);')
    assert gp(f'print(vector({len(fac[0])},i,isprime({fac[0]}[i])));')==[[1]*len(fac[0])]
    from math import prod
    assert prod(p**e for p,e in zip(*fac))==n
    assert any(p not in (2,3,11) and e%6 for p,e in zip(*fac))
    sync=lambda rem:[v for v in combinations_with_replacement(sorted({a for a,b in rem}),3) if v[0]^v[1]^v[2]==0]
    rem=set(map(tuple,r['remaining']));local=[]
    for p,e in zip(*fac):
        if not sync(rem):break
        if p<=3 or 33%p==0 or not e%6:continue
        rec=prime(r,p);local.append(rec);rem.intersection_update(map(tuple,rec['allowed']))
    triples=sync(rem)
    rank=None;reason=None
    if not rem:reason='finite Kummer'
    elif not triples:reason='three-point Kummer'
    else:
        m=r['curves'][0]['model'];u,v,w=m
        rank=gp(f'E=ellinit([0,{u},0,{v},{w}]);T=ellrankinit(E);print(bnfcertify(T[3][1]));print(ellrank(T,2));print(elltors(E));')
        assert rank[0]==1
        if rank[1][1]<=1 and all(any(t) and 0 not in t for t in triples):reason='three-point Kummer and rank at most one'
    r.update(triple=Q,actual_R=R,remaining_ramified=sorted(rem),rank=rank,reason=reason,direct_zero_sum_triples=triples,ramified=local)
    (H/f'{F}-{A}-{B}.json').write_text(json.dumps(r,separators=(',',':'))+'\n')
    return Q,n,reason,triples,(rank and rank[1][:3])
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:
        for result in pool.map(search,inputs()):print(result,flush=True)
