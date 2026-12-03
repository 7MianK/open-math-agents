"""Certify local solubility, and check the genus-one cyclic cubic quotient."""
import json,sys
from concurrent.futures import ThreadPoolExecutor
from short import ROOT,seeds
from triage import gp
sys.path.insert(0,str(ROOT.parent/'r9-fixed-field'))
from places import allgood
def live(r):
    d,a,b,*_=r['planted'];i=r['index'];N,ps,es=seeds[i];q=a**6+32*b**6
    fail,certificate=allgood(d,a,b,N,ps)
    if certificate:(ROOT/f'everywhere-{d}-{a}-{b}-{i}.json').write_text(json.dumps(certificate,separators=(',',':'))+'\n')
    print('local',d,a,b,i,fail,flush=True)
    x=r.copy();x['failing_search_prime']=fail
    f=f'(x^3+15*{a}^2*x^2+15*{a}^4*x+{q})'
    try:
        rank=gp(f'E=ellminimalmodel(ellinit(ellfromeqn(32*{N}*y^3-{f})));r=ellrank(E);print([r[1],r[2],r[3],#r[4],elltors(E)[1],ellrootno(E)]);\n',90)[0]
    except Exception as exc:rank={'error':repr(exc)}
    x['cyclic_cubic_Jacobian']=rank
    print('cyclic',d,a,b,i,rank,flush=True)
    return x
if __name__=='__main__':
    H=int(sys.argv[1]);rows=json.loads((ROOT/f'ranks-{H}.json').read_text())
    rows=[r for r in rows if r['order']==0 and all(isinstance(x,list) and x[0]>0 for x in r['ranks'])]
    with ThreadPoolExecutor(max_workers=2) as p:out=list(p.map(live,rows))
    (ROOT/f'live-{H}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
