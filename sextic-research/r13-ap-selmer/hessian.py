"""Certified quadratic-field isogeny-Selmer upper bounds on AP seed 45."""
import json
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'r10-ratio-covers'))
import selmer
original_gp=selmer.gp
def gp(program):
    return original_gp(program.replace('t=denominator(w);','t=lcm(denominator(polcoef(w,0)),denominator(polcoef(w,1)));'))
selmer.gp=gp
n=16829761372931924273
ps=[740945129,22713910537]
if __name__=='__main__':
    result=[selmer.images(d,k,ps) for d,k in [(-3391,n),(10173,3*n)]]
    (HERE/'hessian.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print([(r['D'],r['stages'],r['live']) for r in result])
