import os
import json,math
from pathlib import Path
from itertools import combinations
from sympy import factorint
HERE=Path(__file__).resolve().parent
def build(idx=45):
    allm=[{int(p):v for p,v in s.items()}for s in json.loads((Path(os.environ['AP_WORK'])/f'masks-{idx}.json').read_text())]
    assert all(s==allm[0] for s in allm)
    masks=allm[0]
    assert masks[5]==[-1]
    # The branch has 5 | z, so write z=5b. Sort by growth of modulus per branch.
    allowed=sorted(((p,[5*r%p for r in v])for p,v in masks.items()if -1 not in v),
                   key=lambda pv:math.log(pv[0])/math.log(len(pv[1])),reverse=True)
    chosen=allowed[:16]
    n=16829761372931924273
    combined=math.prod(p for p,_ in chosen); bound=math.isqrt((5*combined-1)//2)
    def emit(name,n,bound,chosen,filters):
        out=[f'{n} {bound}',str(len(chosen))]
        for p,vs in chosen:out.append(f'{p} {len(vs)} '+' '.join(map(str,vs)))
        out.append(str(len(filters)))
        for p,vs in filters:out.append(f'{p} {len(vs)} '+' '.join(map(str,vs)))
        (Path(os.environ['AP_WORK'])/name).write_text('\n'.join(out)+'\n')
    emit('height-input.txt',n,bound,chosen,allowed[16:56])
    # Plant t=43 as a genuine nonintegral relative scale at huge center.
    # An established progression has H(15473,42459)/43^6 integral.
    d,z=15473,42459; q=43**6; root=d*pow(z,-1,q)%q
    center=10**23+5
    while True:
        step=(root*center)%q + q*(center//(3*q))
        if math.gcd(step,center)==1 and all(center%p for p,_ in chosen):break
        center+=5
    b=center//5
    H=(center-step)**6+center**6+(center+step)**6
    assert H%43**6==0 and 0<step<center<=bound
    control=[]
    for p,_ in chosen:
        r=step*pow(b,-1,p)%p
        control.append((p,[r,-r%p] if r else [r]))
    emit('height-control.txt',H//43**6,bound,control,[])
    print('bound',bound,'CRT modulus',combined,'directions',math.prod(len(v)for p,v in chosen),'control',step,center,43)
if __name__=='__main__':build()
