"""Necessary primitive cube-coordinate conditions for delta*(x+y*omega)^6."""
from functools import cache
from math import gcd
from pathlib import Path
import json
from sympy import primerange

ROOT=Path(__file__).resolve().parent
K=4097


def mul(z,w,m):
    a,b=z;c,d=w
    return (a*c-K*b*d)%m,(a*d+b*c)%m


@cache
def data(p,e):
    m=p**e
    cubes={pow(a,3,m) for a in range(m)}
    directions=[(a,1) for a in range(m)]+[(1,b) for b in range(0,m,p)]
    values=set()
    for z in directions:
        cube=mul(mul(z,z,m),z,m)
        values.add(mul(cube,cube,m))
    return cubes,values


def local(a,b,p,e):
    m=p**e
    cubes,values=data(p,e)
    for z in values:
        u,v=mul((a,b),z,m)
        if (u%p or v%p) and u in cubes and v in cubes:
            return True
    return False


def run():
    gs=[row for row in map(json.loads,(ROOT/'classes.jsonl').read_text().splitlines()) if row[0]=='G']
    tests=[(int(p),1) for p in primerange(3,600) if p%3==1]
    tests += [(2,4),(3,3),(5,2),(7,2),(13,2),(19,2),(31,2),(3,6),(7,3)]
    rows=[]
    for _,target,mask,j1,j2,a,b,nj in gs:
        # Multiplying both coordinates by -1 preserves their being cubes.
        stop=next(((p,e) for p,e in tests if (target*nj)%p and not local(a,b,p,e)),None)
        rows.append(dict(target=target,mask=mask,j=[j1,j2],signs=[-1,1],obstruction=stop))
    (ROOT/'local.json').write_text(json.dumps(rows,indent=1)+'\n')
    from collections import Counter
    print(Counter((r['target'],str(r['obstruction'])) for r in rows))


if __name__=='__main__':run()
