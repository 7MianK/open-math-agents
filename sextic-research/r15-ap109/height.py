"""Find the local sextic planes and form their finite-index lattices."""
import itertools
import json
import math
from pathlib import Path
import shutil
import subprocess
from sympy import Matrix, Poly, symbols

HERE = Path(__file__).resolve().parent
GP = shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
terms = [(i,j,6-i-j) for i in range(7) for j in range(7-i)]
X= symbols("X0 X1 X2")

def gp(command):
    ans = subprocess.run([GP,'-fq'], input=command+'\n', text=True, capture_output=True, check=True)
    assert not ans.stderr, ans.stderr
    return json.loads(ans.stdout)

def gp_matrix(A):
    return '['+';'.join(','.join(map(str,row))for row in A.tolist())+']'

def coefficients(gamma):
    a,b,c = gamma
    powers=[]
    for _ in range(13):
        powers.append(c)
        a,b,c=-12*c,a-60*c,b-30*c
    return [math.factorial(6)//math.prod(map(math.factorial,ex))*powers[ex[1]+2*ex[2]] for ex in terms]

def lines(co,p):
    positions=[(i,j,5-i-j)for i in range(6) for j in range(6-i)]
    grad=[[0]*3 for _ in positions]
    for ex,a in zip(terms,co):
        for i,d in enumerate(ex):
            if d:
                e=list(ex);e[i]-=1;grad[positions.index(tuple(e))][i]=d*a
    mat=gp_matrix(Matrix(grad))
    v=gp(f'V=lift(matker(Mod({mat},{p})));if(!isprime({p})||matsize(V)[2]!=1,error("kernel dimension"));print(Vec(V[,1]))')
    t=next(i for i,x in enumerate(v) if x)
    assert all(sum(x*y for x,y in zip(v,l))%p==0 for l in grad)
    i,j=[x for x in range(3)if x!=t]
    pol='+'.join(f'({a})*x^{e[i]}' for e,a in zip(terms,co)if e[t]==0)
    roots=gp(f'print(Vec(lift(polrootsmod({pol},{p}))))')
    directions=[(1,(-r)%p) for r in roots]
    if all(a%p==0 for a,e in zip(co,terms)if e[i]==6):
        directions.append((0,1))
    result=[]
    for b,c in directions:
        ell=[0,0,0];ell[i]=b;ell[j]=c;ell[t]=-(b*v[i]+c*v[j])*pow(v[t],-1,p)%p
        result.append(ell)
    return result

def line_lattice(ell,p):
    i=next(i for i,x in enumerate(ell)if x%p)
    B=Matrix.eye(3)
    for j in range(3):
        B[i,j]=p if j==i else -int(ell[j])*pow(int(ell[i])%p,-1,p)%p
    return B

def build(name, gamma, p, q):
    co=coefficients(gamma)
    branches=[lines(co,l)for l in (p,q)]
    models=[]
    for a,b in itertools.product(*branches):
        if name=='planted' and (a[0]%p or b[0]%q):continue
        i=len(models)
        B=line_lattice(a,p);B=B*line_lattice(list(Matrix([b])*B),q)
        A=gp_matrix(B)
        B=Matrix(gp(f'A={A};V=A*qflll(A);print(vector(3,i,Vec(V[i,])))'))
        assert abs(B.det())==p*q
        norm=max(sum(map(abs,row)) for row in B.inv().tolist())
        g=B*Matrix(X)
        poly=Poly(sum(k*math.prod(u**e for u,e in zip(g,ex)) for k,ex in zip(co,terms)),*X)
        con=math.gcd(*(int(k)for k in poly.coeffs()))
        coeff=[int(poly.coeff_monomial(ex))//con for ex in terms]
        for ell,l in ((a,p),(b,q)):
            assert all(v%l==0 for v in Matrix([ell])*B)
        (HERE/f'{name}-{i}.in').write_text('\n'.join(map(str,coeff))+'\n')
        models.append(dict(basis=B.tolist(), inverse_norm=str(norm),content=con))
    return dict(primes=[p,q],lines=branches,models=models)

if __name__=='__main__':
    actual=build('row45',[615647778528778658,343943789306256911,11551489899071508],740945129,22713910537)
    planted=build('planted',[18,-16,0],103,197)
    output={'row45':actual,'planted':planted}
    (HERE/'height.json').write_text(json.dumps(output,default=int,indent=1)+'\n')
    for name,v in output.items():
        print(name,[len(ls) for ls in v['lines']],[m['inverse_norm'] for m in v['models']])
