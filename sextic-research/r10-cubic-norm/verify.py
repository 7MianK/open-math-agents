"""Independent Hensel lifts and cubic-symbol obstruction at 19."""
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent
P=19
ROOTS=(7,1,17)

def f(t):return t**3+735*t*t+36015*t+8506257
def df(t):return 3*t*t+1470*t+36015

def valunit(x,p):
    assert x
    e=0
    while x%p==0:e+=1;x//=p
    return e,x%p

def eval_p(vector,r,p=P):
    a,b,c,t=vector
    m=p
    assert f(r)%p==0 and df(r)%p
    while not (u:=(a+b*r+c*r*r)%m):
        m*=m
        r=(r-f(r)*pow(df(r),-1,m))%m
        assert f(r)%m==0
    e,v=valunit(u,p);j,s=valunit(t,p)
    return e-j,v*pow(s,-1,p)%p

def cube_symbol(u,p=P):
    assert u%p
    return pow(u,(p-1)//3,p)

def run():
    data=dict(map(json.loads,(HERE/'plane-reps.jsonl').read_text().splitlines()))
    unit=[eval_p(data[-1],r) for r in ROOTS]
    # An everywhere-nontrivial symbol ensures the actual class of the virtual unit spans.
    assert [e%3 for e,v in unit]==[0]*3
    assert len({cube_symbol(v) for e,v in unit})==1 and cube_symbol(unit[0][1])!=1
    aux=[eval_p(data[-2],r) for r in ROOTS]
    assert [e%3 for e,v in aux]==[0]*3
    assert len({cube_symbol(v) for e,v in aux})==1
    print('unit and dyadic generator characters',[[cube_symbol(v)for e,v in z]for z in (unit,aux)])
    for j in ROOTS:
        coords=[eval_p(data[j],r)for r in ROOTS]
        assert [e%3 for e,v in coords]==[int(r==j)for r in ROOTS]
        i,k=[n for n in range(3)if ROOTS[n]!=j]
        expected=(j-ROOTS[i])*pow(j-ROOTS[k],-1,P)%P
        actual=coords[i][1]*pow(coords[k][1],-1,P)%P
        assert cube_symbol(actual)!=cube_symbol(expected)
        print('selected root',j,'other roots',ROOTS[i],ROOTS[k],
              'source ratio and symbol',expected,cube_symbol(expected),
              'candidate ratio and symbol',actual,cube_symbol(actual))
if __name__=='__main__':run()
