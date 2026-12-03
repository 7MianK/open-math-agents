from search import *
from math import prod
from functools import lru_cache
from sympy import primerange
def h(d,z): return 2*d**6+30*d**4*z**2+30*d**2*z**4+3*z**6
def val(a,p):
    v=0
    while not a%p:a//=p;v+=1
    return v,a
@lru_cache(None)
def chart(p):
    if p<5:
        q=8 if p==2 else 9;seen=set()
        for a in range(4*q):
            for d,z in ((a,1),(1,p*a)):
                v,u=val(h(d,z),p);seen.add((v%6,u%q))
        return seen
    hvals={h(a,1)%p for a in range(p)}|{2}
    if any(h(a,1)%p==0 and (12*a**5+120*a**3+60*a)%p for a in range(p)):return None
    return {v*pow(j,6,p)%p for v in hvals-{0} for j in range(1,p)}
def findbad(n,factors,big):
    for p in list(primerange(2,401))+[3391]:
        v,u=val(n,p);w=chart(p)
        if p<5:
            if (v%6,u%(8 if p==2 else 9))not in w:return p
        elif w is not None and (v%6 or u%p not in w):return p
    return next((p for p,v in factors.items() if p>400 and p!=3391 and v%6 and p not in big),None)
if __name__=='__main__':
    fac=[factorint(r['N'])for r in ROWS];pr=sorted({p for fs in fac for p in fs if p>400 and p!=3391})
    gp='g=2*x^6+30*x^4+30*x^2+3;\n'+''.join(f'p={p};r=polrootsmod(g,p);print([p,isprime(p),if(#r,lift(r[1]),-1)]);\n'for p in pr)
    p=subprocess.run([GP,'-fq'],input=gp,text=True,capture_output=True,check=True);assert not p.stderr
    obs=list(map(json.loads,p.stdout.splitlines()));assert len(obs)==len(pr)
    good={p:r for p,ispr,r in obs if ispr==1 and r>=0 and h(r,1)%p==0 and (12*r**5+120*r**3+60*r)%p}
    (WORK/'local-roots.json').write_text(json.dumps(good))
    bad=[]
    for i,(r,fs)in enumerate(zip(ROWS,fac)):
        b=findbad(r['N'],fs,good)
        if b:bad.append([i,b])
    (WORK/'excluded-place.json').write_text(json.dumps(bad))
    print(len(ROWS),len(pr),len(good),'unproved',len(bad),bad[:20])
