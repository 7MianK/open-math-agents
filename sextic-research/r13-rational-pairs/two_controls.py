"""Plant independent rational pairs with every assignment of the three exceptional bases."""
from pathlib import Path
from collections import defaultdict
from math import gcd,prod
from match_controls import rec,ps,bases
HERE=Path(__file__).resolve().parent
def main():
    scale={k:42//prod(p for i,p in enumerate(ps) if k>>i&1) for k in range(8)}
    index={}
    for k,P in scale.items():
        Q=42//P;b=defaultdict(list)
        for i,(n,u,v,d) in enumerate(rec):b[n*P**6%Q**6].append(i)
        index[k]=b
    out=[]
    for l in range(8):
        for r in range(l,8):
            if l&r:continue
            a=7^l^r;P=scale[l];R=scale[r]
            for f in range(3001,168001):
                if gcd(f,42)!=1:continue
                L=index[l].get(pow(f,6,(42//P)**6));M=index[r].get(pow(f,6,(42//R)**6))
                if not L or not M:continue
                uv=bases(a,f)
                if not uv:continue
                A=uv[0];i=L[0]
                j=next((j for j in M if rec[i][-1]!=rec[j][-1]),M[0])
                T=A**6+P**6*rec[i][0]+R**6*rec[j][0]
                assert (T-f**6)%42**6==0
                out.append((f,l,r,A,i,j,T));break
            else:raise ArithmeticError(l,r)
    (HERE/'two-control-input.txt').write_text(''.join(' '.join(map(str,z))+'\n' for z in out))
if __name__=='__main__':main()
