"""Verify smoothness of every specialized plane conic used in intersection arithmetic."""
import os,sys
from pathlib import Path
os.environ['BRAUER_PRIME']='229'
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ternary-brauer-r8'))
import picard as pc
seen=set()
for s in {pc.s0,pc.s0*pow(pc.z0,4,pc.p)%pc.p}:
    for k in (1,5,7):
        for h,f in pc.basis(s,pow(pc.z0,k,pc.p)):
            if sum(h[0][0])!=2:continue
            v=(pc.x,pc.y,pc.z)
            a=sum(c*pc.prod(t**e for t,e in zip(v,d)) for d,c in h)
            assert int(pc.sy.hessian(a,v).det())%pc.p
            seen.add(h)
print('distinct smooth basis and conjugate conics checked at p=229:',len(seen))
