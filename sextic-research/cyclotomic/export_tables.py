"""Compile the independent residue tests into a small text table for the C++ scan."""
from verify_small import special,FiniteTest
import sys
mods=[64,81,7,13,19,31,37,43,49,61,67,73,79,97,103,109,127,139,151,157,163,169,181,193,199,211,223,229,241,243,256,271,277,283,307,313,331,337,343,349,367,373,379,397]
if __name__=='__main__':
    with open(sys.argv[1],'w') as out:
        print(len(mods),file=out)
        for p in [2,3]:
            for v in range(6):
                rows=special[p][v];print(len(rows),file=out)
                for a in rows:print(*(p**e for e in a),file=out)
        for m in mods:
            p=next(i for i in range(2,m+1) if m%i==0)
            o=FiniteTest(p,m)
            print(m,len(set(o.cid)),len(o.ok),file=out)
            print(*o.cid,file=out)
            for row in sorted(o.ok):print(*row,file=out)
