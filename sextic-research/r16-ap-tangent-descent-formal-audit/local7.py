"""Independent exhaustive Q7 split-field square-class computation in projective coordinates."""
from pathlib import Path
from itertools import product
import json

HERE=Path(__file__).resolve().parent
f=json.loads((HERE.parent/'r16-ap-tangent-descent'/'release'/'first-local.json').read_text())['forms']
q=7;prec=12;K=7**prec
g=[-c for c in f[3]];a=g[0]
def E(poly,e,h):
    return sum(c*e**(3-k)*h**k for k,c in enumerate(poly))
def lift(poly,t):
    u=q
    for _ in range(1,prec):
        (t,)=[t+j*u for j in range(q) if E(poly,t+j*u,1)%(u*q)==0]
        u*=q
    return t
def v(x):
    if not x:return 100
    w=0
    while x%7==0:x//=7;w+=1
    return w
def sq(x):
    k=v(x)
    assert k<100
    return k%2+2*int(pow((x//7**k)%7,3,7)!=1)
rs=[lift(g,0),lift(g,5)]
b=lift(g[::-1],0)
assert v(a)==v(b)==1
units=a//7*pow(b//7,-1,K//7)%(K//7)
lin=[(a,-a*r) for r in rs]+[(units*b,-units)]
S=[-1,1,-1,1]
def possible(e,h,tchart,n):
    vals=[sg*E(form,e,h) for sg,form in zip(S,f)]
    known={sq(t) for t in vals if v(t)<n}
    if len(known)>1:return set()
    D=[c*e+d*h for c,d in lin]
    possible=[]
    for j,(t,(c,d)) in enumerate(zip(D,lin)):
        # The integer coefficients approximate their exact Q7 values to at least 7^11.
        pos=min(n+v(c if tchart==0 else d),prec-1)
        possible.append([sq(t)] if v(t)<pos else [0,1,2,3])
    ans=set()
    for code in product(*possible):
        # Norm(w)=-a^2 G4 has the negative of any fixed signed Gi class.
        if known and (code[0]^code[1]^code[2]^sq(-1)) not in known:continue
        ans.add((code[0]^code[1],code[0]^code[2]))
    return ans
def compute(n):
    a=set()
    for t in range(q**n):a|=possible(t,1,0,n)
    for t in range(0,q**n,q):a|=possible(1,t,1,n)
    return a
res=[sorted(compute(n)) for n in range(1,5)]
control=sorted(possible(117,1,0,8))
assert res[-1]==control and len(control)==1
out=dict(depths=res,sign_pattern=S,control=control)
print(out)
(HERE/'local7.json').write_text(json.dumps(out)+'\n')
