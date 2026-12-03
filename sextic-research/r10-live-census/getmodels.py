"""Compute full 2-Selmer covers, rational rank bounds, and explicit points on new quartics."""
import sys,json,subprocess
from fractions import Fraction as F
from math import gcd
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from census import HERE
GP='/tmp/sextic-pari/usr/bin/gp'
def run(r):
    d,a,b,x,y,z,k=r['row'];i=r['index'];dst=HERE/f'quartic-{d}-{a}-{b}.json'
    if dst.exists():return
    g=gcd(x+y,z);c=F(x-y,g);h=F(k,g**3);A=9*d*a*a;B=6*d*a**4;C=A*d*(a**6+32*b**6)
    P=[A*c*c,4*d*A*c*h]
    prog=f'''a={a};b={b};d={d};A={A};B={B};C={C};E=ellinit([0,B,0,C,0]);P=[{P[0]},{P[1]}];T=[0,0];
z=ellrank(E,1,[P]);print([z[1],z[2],z[3],#z[4]]);
enc(P)=vector(2,k,[numerator(P[k]),denominator(P[k])]);
for(j=1,#z[4],print(enc(z[4][j])));
V=ell2cover(E);print(#V);
for(j=1,#V,my(F=V[j][1],P=V[j][2]);print([Vecrev(F),Vecrev(simplify(substpol(P[1]*y^2,y^2,F))),Vecrev(simplify(P[2]*y^3))]));
'''
    try:q=subprocess.run([GP,'-fq','-s','96M'],input=prog,text=True,capture_output=True,timeout=60)
    except subprocess.TimeoutExpired:return
    if q.stderr:print('err',d,q.stderr[:90],flush=True);return
    rows=list(map(json.loads,q.stdout.splitlines()));k=rows[0][3];sel=rows[k+1]
    assert len(rows)==k+2+sel
    dst.write_text(json.dumps(dict(row=r['row'],A=A,B=B,C=C,P=[[v.numerator,v.denominator] for v in P],rank=rows[0],points=rows[1:k+1],maps=rows[k+2:]),separators=(',',':'))+'\n')
    print(d,r['row'][1:3],sel,rows[0],flush=True)
if __name__=='__main__':
    H=int(sys.argv[1]);rs=[r for r in json.loads((HERE/f'live-{H}.json').read_text()) if r['failed_place'] is None]
    with ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(run,rs))
