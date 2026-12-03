"""The ten generators displayed by Vurusan on Dujella's Z/5 page."""
from fractions import Fraction as Q
from math import gcd
import re,sys
from pathlib import Path
def data(path):
    txt=re.sub(r'<[^>]*>','',Path(path).read_text()).replace('\n',' ')
    a4=int(re.search(r'- (\d+)x',txt).group(1));a6=int(re.search(r'\+ (\d+)\s+Torsion',txt).group(1))
    points=[tuple(map(int,m)) for m in re.findall(r'\[(-?\d+), (-?\d+)\]',txt)]
    assert len(points)==14
    return -a4,a6,points[:4],points[4:]
def params(a4,T):
    r,t=T
    a3=2*t+r+1;s=Q(3*r*r+2*r+a4-t,a3);a2=1+3*r-s*s-s;u=a3/a2
    b=-a2/u**2;assert (1+2*s)/u==1-b
    return b,r,t,s,u
def main(path):
    a4,a6,ts,G=data(path);T=ts[0]
    for x,y in ts+G:assert y*y+x*y+y==x**3+x*x+a4*x+a6
    b,r,t,s,u=params(a4,T)
    from sympy import factorint
    print('Tate b',b,'numerator and denominator factors',factorint(abs(b.numerator)),factorint(b.denominator))
    gg=[str([1,1,1,a4,a6]),str(ts[0]),str(G).replace('(','[').replace(')',']')]
    Path('source.gp').write_text('curve='+gg[0]+';T='+gg[1].replace('(','[').replace(')',']')+';G='+gg[2]+';\n')
    Path('b.txt').write_text(str(b)+'\n')
if __name__=='__main__':main(sys.argv[1])
