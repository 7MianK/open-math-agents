"""Good-prime completeness for the simultaneous degree-18 Kummer covering."""
from local_joint import *
from sympy import primerange
from math import gcd
@lru_cache(None)
def sets(p):return [{pow(j,3,p) for j in range(p)}]*2+[{j*j%p for j in range(p)}]
def search(fs,p):
    cs=[[u%p for u in c] for c in fs]; residues=sets(p)
    if all(c[0] in good for c,good in zip(cs,residues)):return -1
    for x in range(p):
        ok=True
        for c,good in zip(cs,residues):
            z=0
            for u in c:z=(z*x+u)%p
            if z not in good:ok=False;break
        if ok:return x
    return None
def run():
    prev=json.loads((HERE/'local-small.json').read_text());excluded={tuple(t[:4]) for t in prev}
    bads=json.loads((HERE/'local-bad.json').read_text());byrow={tuple(t[:4]):{int(p):v for p,v in t[4].items()} for t in bads}
    result=[]
    for r,j,fs in records():
        key=(r['F'],r['U'],r['V'],j)
        if key in excluded:continue
        bad=byrow[key]
        if any(a[0]=='empty' for a in bad.values()):continue
        wit={}
        for p in primerange(5,3137):
            if p in bad:continue
            w=search(fs,p)
            if w is None:
                print('good empty',key,p,flush=True)
                break
            wit[p]=w
        else:p=None
        result.append([*key,p,wit])
    (HERE/'local-good.json').write_text(json.dumps(result)+'\n')
    print('checked',len(result),'surviving',sum(t[4] is None for t in result),flush=True)
if __name__=='__main__':run()
