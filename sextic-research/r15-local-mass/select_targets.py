from fractions import Fraction
from math import gcd
from pathlib import Path
import sys

def select(lower,upper,count):
    score=[Fraction(1)]*(upper-lower+1)
    for p,u,z in (map(int,l.split()) for l in Path('good-100000.txt').read_text().splitlines()):
        if p>397:break
        if p in (5,7):continue
        factor=Fraction(z,u)
        for f in range(lower+(-lower)%p,upper+1,p):score[f-lower]*=factor
    pairs=sorted(((score[f-lower],-f) for f in range(lower,upper+1) if gcd(f,42)==1),reverse=True)
    for w,neg_f in pairs[:count]:print(-neg_f,w.numerator,w.denominator)
if __name__=='__main__':select(*map(int,sys.argv[1:]))
