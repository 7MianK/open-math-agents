"""Screen the eleven locally soluble positive-rank genus-31 inputs after dropping d."""
import json
import sys
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path

from sieve import ROOT,models,generate,run
from family import seeds
from ramified import prime

def task(job):
    a,b,i=job
    path=ROOT/f'fixed-{a}-{b}-{i}.json'
    if path.exists():return 'cached',job
    n,ps,es=seeds[i]
    curves=[generate(m,False) for m in models(a,b,n)]
    r=run(a,b,n,550,curves=curves)
    ram=[]
    remaining=set(map(tuple,r['remaining']))
    if remaining:
        q=a**6+32*b**6
        for p,e in zip(ps,es):
            if p<=3 or e%6==0 or q%p==0:continue
            try:loc=prime(r,p)
            except (ArithmeticError,AssertionError):continue
            ram.append(loc)
            remaining.intersection_update(map(tuple,loc['allowed']))
            if not remaining:break
    r['ramified']=ram;r['remaining_with_ramified']=sorted(remaining)
    path.write_text(json.dumps(r,separators=(',',':'))+'\n')
    return job,r['remaining_with_ramified'],[x['p'] for x in r['used']],[x['p'] for x in ram]
def jobs(height=15):
    r=json.loads((ROOT.parent/'r10-live-census'/f'live-{height}.json').read_text())
    return list(dict.fromkeys((*rr['row'][1:3],rr['index']) for rr in r if rr['failed_place'] is None))
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=2) as ex:
        futures=[ex.submit(task,job) for job in jobs(int(sys.argv[1]) if len(sys.argv)>1 else 15)]
        for f in as_completed(futures):
            try:print(f.result(),flush=True)
            except Exception as e:print(repr(e),flush=True)
