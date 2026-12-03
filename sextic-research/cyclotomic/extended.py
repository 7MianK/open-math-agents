"""Eliminate allocations with squarefree quadratic product 3, then test the others."""
import argparse
import json
import itertools
import math
from pathlib import Path
from descent import allocations, ResidueTest, MODULI, factor

def exceptional(c):
    n=3*c[2]*c[3]
    return math.isqrt(n)**2!=n

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('bound',type=int)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    shapes=list(s for s in itertools.combinations_with_replacement(range(1,args.bound+1),4) if math.gcd(*s)==1)
    coeffs={sum(x**6 for x in shape) for shape in shapes}
    # Process in small chunks to bound memory, reusing each exact local test.
    small=[ResidueTest(m) for m in MODULI[:7]]
    pending={}
    for K in sorted(coeffs):
        row=[c for c in allocations(K) if exceptional(c)]
        for t in small:
            if not row:break
            row=[c for c in row if t.permits(c)]
        if row:pending[K]=row
    print('initial',len(shapes),len(coeffs),'after seven screens',len(pending),flush=True)
    for m in MODULI[7:]:
        if not pending:break
        t=ResidueTest(m)
        for K in list(pending):
            row=[c for c in pending[K] if t.permits(c)]
            if row:pending[K]=row
            else:del pending[K]
    with args.output.open('w') as f:
        for s in shapes:
            K=sum(x**6 for x in s)
            print(json.dumps({'shape':s,'K':K,'unresolved':pending.get(K,[])}),file=f)
    print('unresolved coefficients',len(pending),'assignments',sum(map(len,pending.values())),flush=True)
if __name__=='__main__':main()
