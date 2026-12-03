"""Compute the residue disks of every 3-Kummer coset in the discovered rank-two subgroup."""
from recover import *
from itertools import product

def summarize(row, cert):
    k=row[0]; P,R=map(point,[cert['marked'],cert['additional']]); H=(Q(0),Q(4*k))
    def info(i,j,l):
        Z=add(add(mul(i,P),mul(j,R)),mul(l,H))
        if not Z or Z[0]==0: # stay in same global and closely related local Kummer class
            i+=3;Z=add(add(mul(i,P),mul(j,R)),mul(l,H))
        out=inverse(row,Z)
        if not out:return None
        U,W=out
        def mod3(v):
            if v.denominator%3==0:return None
            return v.numerator*pow(v.denominator,-1,3)%3
        return dict(ijk=[i,j,l],mod3=[mod3(U),mod3(W)],square3=list(map(local3_square,out)),positive=[U>0,W>0])
    rows=[info(i,j,l) for i,j,l in product(range(-1,2),range(-1,2),range(3))]
    generators=[info(4,0,0),info(1,3,0)]
    return dict(seed=cert['seed'],generators=generators,admissible=[r for r in rows if r is not None])
def main():
    rows=json.loads((ROOT/'screened.json').read_text()); jumps=json.loads((ROOT/'viable-jumps.json').read_text())
    out=[summarize(rows[int(i)],v['data']) for i,v in jumps.items()]
    (ROOT/'cosets.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(json.dumps(out))
if __name__=='__main__':main()
