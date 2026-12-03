"""Check the control solutions exhaustively without using CRT or a lattice basis."""
import math,re,sys
from pathlib import Path
from prepare import ROOT,local,gp_roots


def main(gp):
    rr=gp_roots(gp,[11,17,19]); count=0
    for p in (2,3,5,11,13):
        for e in (1,2,3):
            q=p**e; m,rs=local(p,e,rr)
            assert m==q and sorted(rs)==[t for t in range(q) if (t**6+65)%q==0];count+=1
    print('prime-power exhaustive checks',count)
    out=(ROOT/'controls.txt').read_text().splitlines();fnd={};sites={}
    for line in out:
        row={k:int(v) for k,v in re.findall(r'([A-Za-z]+)=(-?\d+)',line)}
        key=row['f'],row['a']
        if line.startswith('POINT'):fnd.setdefault(key,[]).append(tuple(row[k] for k in ('u','v','t')))
        if line.startswith('ROW'):sites[key]=row['sites']
    src=iter((ROOT/'controls.in').read_text().splitlines());total=int(next(src));raw=0;nsolutions=0
    for _ in range(total):
        f,a,n,h,tmax,umax,vmax,step,rows=map(int,next(src).split());roots=[]
        for _ in range(rows):
            r,x1,y1,x2,y2=map(int,next(src).split());roots.append(r)
            assert x1*y2-x2*y1==2*n*step
        # Direct horizontal scan (no basis reduction) independently counts rectangle sites.
        number=0
        for v in range(step,vmax+1,step):
            for r in roots:
                first=r*v%n or n
                if first<=umax:number+=1+(umax-first)//n
        assert number==sites[f,a];raw+=number
        by_sixth={65*v**6:v for v in range(1,vmax+1)};expected=[]
        for t in range(1,tmax+1):
            for u in range(1,umax+1):
                v=by_sixth.get(n*t**6-u**6)
                if v and math.gcd(u,v)==1:expected.append((u,v,t))
        assert sorted(expected)==sorted(fnd.get((f,a),[]));nsolutions+=len(expected)
    print('independent rectangle and exhaustive sixth-power recovery',total,'fixtures',raw,'sites',nsolutions,'points')

if __name__=='__main__':main(sys.argv[1])
