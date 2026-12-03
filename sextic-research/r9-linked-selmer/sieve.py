"""Relative 3-isogeny descent of the square-coordinate ternary diagonal cubic."""
from candidates import ROOT,S,D,d,f
from isogeny import fieldpow
from lift_points import add
from sympy import primerange
import json

def chi(x,y,den,p,omega=None):
    inv=pow(den,-1,p)
    if p%3==2:
        return fieldpow((x*inv%p,y*inv%p),(p*p-1)//3,p)
    return pow((x+y*omega)*inv%p,(p-1)//3,p)

def get_images(S,D,p):
    n=S*D
    sq={u*u%p for u in range(p)}
    cs={}
    for v in sq:cs.setdefault(v**3%p,[]).append(v)
    out=set(); invD=pow(D,-1,p)
    for u in sq:
        for v in cs.get((1-S*u**3)*invD%p,()):
            x=(-4*n*u*v)%p; y=4*n*(S*u**3-D*v**3)%p
            assert (y*y-x**3-16*n*n)%p==0
            out.add((x,y))
    if -D*pow(S,-1,p)%p in {pow(x,6,p) for x in range(1,p)}:
        out.add(None)
    return out

def local(S,D,f,classes,p):
    n=S*D;inv=pow(f,-1,p)
    assert (S-D-f**6)%p==0
    base=(4*n*pow(inv,4,p)%p,4*n*(S+D)*pow(inv,6,p)%p)
    need=get_images(S,D,p)
    sq={}
    for r in range(p):sq.setdefault(r*r%p,[]).append(r)
    omega=(next(r for r in range(p) if (r*r+r+1)%p==0) if p%3==1 else None)
    common=chi(1,0,1,p,omega); possible=set()
    for x in range(p):
        for y in sq.get((x**3-432*n*n)%p,()):
            if x==0:
                image=None
            else:
                Y=y*(x**3+3456*n*n)*pow(27*x**3,-1,p)%p
                X=(x**3-1728*n*n)*pow(9*x*x,-1,p)%p
                assert (Y*Y-X**3-16*n*n)%p==0
                image=(X,Y)
            if add(image,base,p) not in need:continue
            if omega is not None and (y+12*n*(1+2*omega))%p==0:
                # Norm = x^3, so use the inverse conjugate class at this nontrivial torsion point.
                val=pow(chi(y-12*n,-24*n,1,p,omega),-1,p)
            else:
                val=chi(y+12*n,24*n,1,p,omega)
            possible.add(val)
    if base in need:possible.add(common)
    allowed=[i for i,(x,y,den) in enumerate(classes) if chi(x,y,den,p,omega) in possible]
    return allowed,possible,len(need)

def run(S,D,f,classes,limit):
    survivors=set(range(len(classes)));used=[]
    for p in primerange(5,limit):
        p=int(p)
        if 6*S*D*f%p==0:continue
        localset,poss,image_count=local(S,D,f,classes,p)
        new=survivors.intersection(localset)
        if new!=survivors:
            used.append(dict(prime=p,images=image_count,allowed=localset,remaining=sorted(new)))
            print('p',p,'images',image_count,'remaining',len(new),flush=True)
        survivors=new
        if not new:break
    return dict(used=used,remaining=sorted(survivors))
if __name__=='__main__':
    c=json.loads((ROOT/'eisenstein.json').read_text())['classes']
    r=run(S,D,f,c,1000)
    (ROOT/'relative.json').write_text(json.dumps(r,separators=(',',':'))+'\n')
    print('initial',len(c),'remaining',len(r['remaining']))
