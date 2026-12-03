"""All f-1 not divisible by 42, in the stated band, with the four other terms unrestricted."""
from collections import Counter
from pathlib import Path
import math, sys, subprocess
lo,hi=map(int,sys.argv[1:])
keep=[]
for f in range(lo,hi+1):
    z=f-1
    if z%42==0 or math.gcd(f,42)!=1: continue
    if all(z%p==0 or pow(z,6,p**6)==pow(f,6,p**6) for p in (2,3,7)):
        keep.append(f)
kinds=Counter(math.gcd(f-1,42) for f in keep)
print(f'interval {lo}..{hi}; tests exhaustive for 42 not dividing f-1; eligible RHS by gcd {dict(sorted(kinds.items()))}',flush=True)
assert set(kinds)<={6,14}, 'unimplemented mixed-exception branch in this interval'
for f in keep:
    p=subprocess.run([str(Path(__file__).resolve().parent/'all_exceptional'),str(f)],capture_output=True,text=True,check=True)
    print(p.stdout,end='',flush=True)
    if 'FOUND' in p.stdout:break
else: print('COMPLETE: no positive identity with an f-1 term not divisible by 42.',flush=True)
