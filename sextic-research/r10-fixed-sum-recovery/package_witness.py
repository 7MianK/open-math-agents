"""Build the deterministic, standalone local-exclusion certificate."""
from pathlib import Path
from math import gcd
import hashlib,json
from sympy import factorint
from recover import ROOT
def main():
    base=json.loads((ROOT/'sum-3-2.json').read_text());extra={r['index']:r for r in json.loads((ROOT/'strong-3-2.json').read_text())}
    rows=[];need={2,3,7}
    for i,r in enumerate(base):
        n=r['N']
        if 'exclude' in r:
            p,e=r['exclude'];rows.append([n,0,p,e]);need.add(p)
        elif 'exclude' in extra[i]:
            p,q=extra[i]['exclude'];v=1;e=0
            while v<q:v*=p;e+=1
            assert v==q;rows.append([n,1,p,e]);need.add(p)
        else:rows.append([n])
    cert={}
    def prime(p):
        if p==2 or str(p) in cert:return
        proof=[]
        for q,e in factorint(p-1).items():
            q=int(q);prime(q)
            for a in range(2,p):
                if pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//q,p)-1,p)==1:break
            else:raise AssertionError
            proof.append([q,e,a])
        cert[str(p)]=proof
    for p in sorted(need):prime(p)
    digest=hashlib.sha256((''.join(str(r[0])+'\n' for r in rows)).encode()).hexdigest()
    out=dict(N_digest=digest,cases=rows,prime_certificates=cert,positive_control=[3254827835538808896,"706","12968/13","14764/13"])
    (ROOT/'fixed-3-2-local-cert.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(digest,len(rows),len(cert),len(need))
if __name__=='__main__':main()
