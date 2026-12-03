"""Apply independently reusable Gaussian and cyclotomic factor descents to the new inputs."""
from pathlib import Path
from math import prod
from collections import Counter
import sys,json,shutil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'r13-free-pair'))
import descent,split,joint
def go(n,fac):
    ga=[(a,b,descent.screen(a,b,fac)) for a,b in descent.allocations(fac)]
    if all(v for a,b,v in ga):return [n,ga,[],[]]
    ds=[(a,b,split.tryrow(a,b,fac,n==2)) for a,b in split.allocations(fac)]
    js=[]
    for A,B,reason in ds:
        if reason:continue
        a1=[[a,b,joint.test((a,b),B,True)] for a,b in descent.allocations([(p,e) for p,e in fac if A%p==0])]
        a2=[[a,b,joint.test((a,b),A,False)] for a,b in joint.ereps([(p,e) for p,e in fac if B%p==0])]
        js.append((A,B,a1,a2))
    return [n,ga,ds,js]
def main():
    rows=json.loads((here/'everywhere.json').read_text())
    descent.certify_primes(shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp',{p for _,fs,_ in rows for p,e in fs})
    out=[go(n,fs) for n,fs,_ in rows]
    (here/'descent.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    cnt=Counter();alive=[]
    for n,g,d,j in out:
        if not any(r is None for a,b,r in g):cnt['Gaussian']+=1
        elif not any(r is None for a,b,r in d):cnt['rational split']+=1
        elif not any(any(z is None for a,b,z in G) and any(z is None for a,b,z in H) for _,_,G,H in j):cnt['Gaussian-Eisenstein']+=1
        else:alive.append(n)
    print('all surviving local factor lists prime-certified; outcomes',dict(cnt),'remaining',len(alive),alive,flush=True)
    print('controls')
    for u,v in [(1,3),(2,3),(3,4)]:
        from sympy import factorint
        n=u**6+v**6;fs=[(int(p),int(e)) for p,e in factorint(n).items()]
        rr=go(n,fs);assert any(any(z is None for a,b,z in G) and any(z is None for a,b,z in H) for _,_,G,H in rr[3])
        print(n,u,v,'survived',flush=True)
if __name__=='__main__':main()
