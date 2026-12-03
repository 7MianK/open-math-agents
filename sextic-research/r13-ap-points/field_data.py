"""Compute the quadratic twist parameters and all affine residue directions."""
import json,sys
from math import prod
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'r12-ap-reverse'))
from split_ap import gp,GP
def cubic(m,a,b):return m*a**3+30*a*a*b+30*a*b*b+(5-m)*b**3
def build():
    rows=json.loads((ROOT.parent/'r12-ap-reverse/root-survivors.json').read_text())
    raw=[(r['N'],r['FAB']) for r in rows]
    raw.extend([(794,None),(6967932796229830049,None),(64889073507831674762,None),(5*cubic(2,3,5),None)])
    ns=sorted({n for n,fab in raw})
    result=gp(''.join(f'ff=factorint({n});print([Vec(ff[,1]~),Vec(ff[,2]~)]);\n' for n in ns))
    fs={n:dict(zip(*l)) for n,l in zip(ns,result)}
    K={n:prod(p for p,e in f.items() if e%2) for n,f in fs.items()}
    ps=sorted({p for n in ns for p,e in fs[n].items() if e%2 and p>3})
    roots={}
    for m in (2,3):
        r=gp(f'g={m}*x^3+30*x^2+30*x+{5-m};\n'+''.join(f'print([isprime({p}),Vec(lift(polrootsmod(g,{p})))]);\n' for p in ps))
        assert all(j==1 for j,rr in r)
        roots[m]={p:list(set(rr)) for p,(j,rr) in zip(ps,r)}
    data=dict(rows=[[n,K[n],fab] for n,fab in raw],factors={k:[p for p,e in fs[n].items() if e%2] for n,k in K.items()},roots=roots)
    (ROOT/'fields.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':build()
