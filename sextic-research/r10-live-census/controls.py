"""Run the complete Kummer tree on genuine positive points on each quartic."""
from sympy import factorint
from math import prod
from mwtree import *
from fractions import Fraction as F
def test(H):
    rows=[r for r in json.loads((HERE/f'live-{H}.json').read_text()) if r['failed_place'] is None]
    out=[]
    for r in rows:
        d,a,b,x,y,z,k=r['row'];n=x**6+y**6+z**6
        fac=factorint(n);g=prod(int(p)**(v//6) for p,v in fac.items())
        n//=g**6;ps=[int(p) for p,v in fac.items() if v%6];es=[fac[p]%6 for p in ps]
        seeds.append([n,ps,es]);new=dict(r,index=len(seeds)-1)
        check=run(new,2);seeds.pop()
        assert check['leaves'],(r,n,g)
        assert (F(x,g)**6+F(y,g)**6+F(z,g)**6)==n
        out.append(dict(row=r['row'],N=n,scale=g,leaves=len(check['leaves'])))
    (HERE/f'control-{H}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(len(out))
if __name__=='__main__':test(int(sys.argv[1]))
