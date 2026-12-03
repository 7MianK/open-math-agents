from candidates import ROOT,S,D,d,f
from sieve import get_images
from lift_points import add,mult
from sympy import primerange
import json

def on_prime(S,D,f,p,classes):
    n=S*D; inv=pow(f,-1,p)
    base=(4*n*pow(inv,4,p)%p,4*n*(S+D)*pow(inv,6,p)%p)
    target=get_images(S,D,p)
    sq={}
    for r in range(p):sq.setdefault(r*r%p,[]).append(r)
    good=set()
    for x in range(p):
        for y in sq.get((x**3+16*n*n)%p,()):
            R=(x,y)
            if add(mult(3,R,p),base,p) not in target: continue
            val=(y-4*n)%p
            if not val:
                # Other factor y+4n is nonzero and the norm x³ is a cube.
                val=pow((y+4*n)%p,-1,p)
            good.add(pow(val,(p-1)//3,p))
    if base in target:good.add(1)
    return [i for i,k in enumerate(classes) if pow(k%p,(p-1)//3,p) in good]

def cyclic_sieve(S,D,f,limit,B):
    n=S*D;survivors=set(range(B));used=[]
    for p in primerange(5,limit):
        p=int(p)
        if 6*n*f%p==0:continue
        inv=pow(f,-1,p)
        base=(4*n*pow(inv,4,p)%p,4*n*(S+D)*pow(inv,6,p)%p)
        if mult(B,base,p) is not None:continue
        target=get_images(S,D,p);cyc=[];Q=None
        while not cyc or Q is not None:
            cyc.append(Q in target);Q=add(Q,base,p)
        new={i for i in survivors if cyc[i%len(cyc)]}
        if len(new)<len(survivors):
            used.append(dict(p=p,period=len(cyc),allowed=[i for i,x in enumerate(cyc) if x],remaining=len(new)))
        survivors=new
        if not new:break
    return dict(period=B,used=used,remaining=len(survivors),sample=sorted(survivors)[:20])

if __name__=='__main__':
    cs=json.loads((ROOT/'rational.json').read_text())['classes']
    surv=set(range(len(cs)));used=[]
    for p in primerange(7,2000):
        p=int(p)
        if p%3!=1 or 6*d*f%p==0:continue
        local=on_prime(S,D,f,p,cs)
        new=surv.intersection(local)
        if new!=surv:
            used.append(dict(p=p,allowed=local,remaining=sorted(new)))
            print(p,len(new),flush=True)
        surv=new
        if not new:break
    cyclic=cyclic_sieve(S,D,f,400,5040)
    (ROOT/'second-lift.json').write_text(json.dumps(dict(used=used,remaining=sorted(surv),cyclic=cyclic),separators=(',',':'))+'\n')
    print('relative 3x3',len(surv),'cyclic',cyclic['remaining'])
