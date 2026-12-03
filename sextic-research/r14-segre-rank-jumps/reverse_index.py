"""Index all primitive sixth-power families by an exact-squareclass fingerprint."""
import json,subprocess,sys
from math import gcd
from seeds import ROOT,GP
def main(H):
    ps=[(a,b,a**6+b**6) for b in range(1,H+1) for a in range(1,b+1) if gcd(a,b)==1]
    p=subprocess.run([GP,'-fq'],input=''.join(f'print(Vec(select(x->x[2]%2,Vec(factor({s})~))));\n' for a,b,s in []),capture_output=True,text=True)
    with (ROOT/'reverse-index.txt').open('w') as fp:
        for st in range(0,len(ps),4000):
            rs=ps[st:st+4000]
            code=''.join(f'f=factor({s});print([Vec(f[,1]~),Vec(f[,2]~)]);\n' for a,b,s in rs)
            p=subprocess.run([GP,'-fq'],input=code,capture_output=True,text=True,check=True)
            assert not p.stderr,p.stderr
            for (a,b,s),l in zip(rs,p.stdout.splitlines(),strict=True):
                P,E=json.loads(l);odd=[p for p,e in zip(P,E) if e%2]
                print(a,b,s,len(odd),*odd,file=fp)
    print(len(ps))
if __name__=='__main__':main(int(sys.argv[1]))
