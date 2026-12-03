"""Exact branch discriminants for the two-parameter direct-tangent family."""
from itertools import combinations
from fractions import Fraction
from flint import fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(["x","z","k","m"])
x,z,k,m = ring.gens()
model = (z+x*x+k-m*k)*(z+x*x+k)**2-(z**3+1)*(1-x**3)**2
branch = model.discriminant(1)//(1-x**3)**2
branch = branch//branch.content()
discriminant = branch.discriminant(0)
factors = discriminant.factor()[1]
exceptional = sorted(((g,n) for g,n in factors if g.degrees()[2]>1), key=lambda item:item[0].degrees()[2])

def coefficient(f, variable, degree):
    terms = {}
    for monomial, value in f.to_dict().items():
        if monomial[variable]==degree:
            monomial=list(monomial)
            monomial[variable]=0
            terms[tuple(monomial)]=value
    return ring.from_dict(terms)

def rational_zeros(f):
    roots = []
    for factor, _ in f.factor()[1]:
        if factor.degrees()[3]==1:
            lin=int(coefficient(factor,3,1).to_dict()[(0,0,0,0)])
            const=int(factor.to_dict().get((0,0,0,0),0))
            roots.append(Fraction(-const, lin))
    return sorted(roots)

def main():
    assert branch.degrees()==(14,0,6,3)
    leading = coefficient(branch,0,14)
    assert len((leading//(k*(m-3))**2).to_dict())==1
    assert [(f.degrees()[2],n) for f,n in exceptional]==[(3,1),(15,3),(18,1)]
    print("Residual discriminant degree in x", branch.degrees()[0])
    print("Mixed factors, pairs (degree in k, multiplicity)",[(f.degrees()[2],n) for f,n in exceptional])
    print("Other factors",[(str(f),n) for f,n in factors if f.degrees()[2]<=1])
    roots=set()
    for f,_ in exceptional:
        r=rational_zeros(f.discriminant(2)); roots.update(r)
        print("Discriminant of k-degree",f.degrees()[2], "rational m-roots",*r)
    for ((f,_),(g,_)) in combinations(exceptional,2):
        r=rational_zeros(f.resultant(g,2)); roots.update(r)
        print("Resultant of k-degrees",f.degrees()[2],g.degrees()[2],"rational m-roots",*r)
    assert roots=={Fraction(0),Fraction(3,4),Fraction(1),Fraction(3,2),Fraction(3)}
    print("Complete exceptional rational m:",*sorted(roots))
if __name__=="__main__":
    main()
