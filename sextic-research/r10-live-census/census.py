"""Search new fixed sums, giving preference to everywhere-soluble curves before rank work."""
from pathlib import Path
import json,sys,time
from sympy import factorint,primerange
from concurrent.futures import ThreadPoolExecutor,as_completed
HERE=Path(__file__).parent
sys.path.insert(0,str(HERE.parent/'r9-fixed-new'))
from short import make,filter_,seeds
from triage import models,rankspec,gp,planted
sys.path.insert(0,str(HERE.parent/'r9-fixed-field'))
from places import sqr_at,allgood,polys,kth
from target import gp as GP
def early(x):
    row,i=x;d,a,b=row[:3];N,pp,ee=seeds[i]
    for p in sorted(set(primerange(2,91))|{q for t in (d,a,b) for q in factorint(t) if q<2000}):
        if any(sqr_at(d,a,b,N,j,1,p) for j in range(min(80,10*p))):continue
        if any(sqr_at(d,a,b,N,1,j*p,p) for j in range(min(p,8))):continue
        if p>=5:
            f=f'(x^2+{a}^2)*(x^4+14*{a}^2*x^2+{a}^4)+32*{b}^6'
            rt=gp(f'print(Vec(lift(polrootsmod({f},{p}))));\n',10)[0]
            if any((v:=polys(d,a,b,j,1)[1])%p and 6*j*(j**4+10*a*a*j*j+5*a**4)%p and kth(v,1,p,2) for j in rt):continue
        return False
    return True
def work(H,lower=0):
    path=HERE/f'raw-{H}.json'
    if path.exists():raw=json.loads(path.read_text())
    else:
        rr=make(H)
        if lower:
            previous={tuple(s[:3]) for s in make(lower)}
            rr=[s for s in rr if tuple(s[:3]) not in previous]
        n,raw=filter_(rr,GP);path.write_text(json.dumps(raw,separators=(',',':'))+'\n')
        print('new rows',len(rr),'initial',n,'past ramified',len(raw),flush=True)
    raw=[x for x in raw if x[0][:3]!=[541977,7,8] and early(x)]
    print('early',len(raw),flush=True);(HERE/f'early-{H}.json').write_text(json.dumps(raw,separators=(',',':'))+'\n')
    js={}
    for r,i in raw:
        d,a,b=r[:3];N=seeds[i][0]
        for j,E in enumerate(models(a,b,N)):js[a,b,i,j]=E
    rs={}
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs=[pool.submit(rankspec,(key,E)) for key,E in js.items()]
        for fut in as_completed(jobs):
            key,status=fut.result();rs[key]=status
    tested=[]
    for r,i in raw:
        d,a,b=r[:3];ranks=[rs[a,b,i,j] for j in (0,1)]
        if not all(isinstance(v,list) and v[0]>0 for v in ranks):continue
        if planted(r)!=0:continue
        fail,cert=allgood(d,a,b,seeds[i][0],seeds[i][1])
        x=dict(row=r,index=i,ranks=ranks,failed_place=fail);tested.append(x)
        print('rank-positive',r[:3],i,fail,flush=True)
        if cert:(HERE/f'everywhere-{d}-{a}-{b}-{i}.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    (HERE/f'rank-data-{H}.json').write_text(json.dumps([[k,v] for k,v in rs.items()],separators=(',',':'))+'\n')
    (HERE/f'live-{H}.json').write_text(json.dumps(tested,separators=(',',':'))+'\n')
if __name__=='__main__':work(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 0)
