"""Cross-check the actual lattice determinants against ABB (2013), Remark 3.5."""
from pathlib import Path
from fractions import Fraction
import sys,subprocess
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'r9-source-descent'))
import lattice as z

def metric(cs):
    size=sum(1 if k==(3,3,3,3) else 2 for k in cs)
    matrix=[[0]*size for _ in range(size)]
    i=0
    for k in cs:
        coeff=(-1,0)
        for r in k:
            coeff=z.mul(coeff,z.add(z.ONE,z.neg(z.U[r])))
        assert not coeff[1]
        weight=Fraction(coeff[0],216)
        if k==(3,3,3,3):
            matrix[i][i]=weight
            i+=1
        else:
            matrix[i][i]=matrix[i+1][i+1]=2*weight
            matrix[i+1][i]=matrix[i][i+1]=weight
            i+=2
    return z.gpmat(matrix)

ac=[k for k in z.characters() if not z.is_trans(k)]
tc=[k for k in z.characters() if z.is_trans(k)]
a,t=z.eval_generators(ac),z.eval_generators(tc)
c=[v for k in ac for v in z.coordinates(k,z.line_c(k))]
gp=f'''A={z.gpmat(a)};
T={z.gpmat(t)};
AP=mathnf(A*matkerint(T)); TP=mathnf(T*matkerint(A));
P=matconcat([1,matrix(1,85);-{z.gpval(c)}~,6*AP]);
M=TP~*{metric(tc)}*TP;
H=P~*matconcat([6,matrix(1,85);matrix(85,1),{metric(ac)}])*P/36;
if(denominator(H)!=1 || denominator(M)!=1 || matdet(M)!=2^40*3^30 || matdet(H)!=-2^40*3^30,error("discriminant mismatch"));
print("Actual Pic and T lattice forms are integral, with signed discriminants -2^40*3^30 and 2^40*3^30.");
quit
'''
out=subprocess.run([sys.argv[1],'-fq','-s','256M'],input=gp,capture_output=True,text=True)
assert not out.stderr and 'Actual Pic' in out.stdout,(out.stderr,out.stdout)
print(out.stdout,end='')
