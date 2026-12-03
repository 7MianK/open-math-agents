import json,math,itertools,subprocess,os
from pathlib import Path
from sympy import Matrix
HERE=Path(__file__).resolve().parent
GP=os.environ.get('GP','gp')
terms=json.loads((HERE/'model.txt').read_text().splitlines()[0])[1]
content=math.gcd(*(e for i,j,k,e in terms))
terms=[([i,j,k],e//content)for i,j,k,e in terms]
def eval_f(v):
    return sum(e*math.prod(a**b for a,b in zip(v,ee))for ee,e in terms)
def gp(cmd):
    p=subprocess.run([GP,'-fq'],input=cmd+'\n',text=True,capture_output=True,check=True);assert not p.stderr,p.stderr
    return json.loads(p.stdout)
def lines(p):
    positions=list((i,j,2-i-j)for i in range(3)for j in range(3-i));mat=[[0]*3 for k in positions]
    for ex,c in terms:
        for i,n in enumerate(ex):
            if n:
                d=list(ex);d[i]-=1;mat[positions.index(tuple(d))][i]+=n*c
    a='['+';'.join(','.join(map(str,r))for r in mat)+']'
    v=gp(f'K=lift(matker(Mod({a},{p})));if(!isprime({p})||matsize(K)[2]!=1,error("bad kernel"));print(K[,1]~)'); assert all(sum(x*y for x,y in zip(l,v))%p==0 for l in mat)
    t=next(i for i in range(3)if v[i]);s=[i for i in range(3)if i!=t]; inv=pow(v[t],-1,p)
    base=[]
    pol='+'.join(str(c)+'*x^'+str(ex[s[0]]) for ex,c in terms if not ex[t])
    roots=gp(f'print(Vec(lift(polrootsmod({pol},{p}))))')
    for q in roots:
        l=[0]*3;l[s[0]]=1;l[s[1]]=(-q)%p;l[t]=(q*v[s[1]]-v[s[0]])*inv%p;base.append(l)
    if not any(ex[s[0]]==3 and c%p for ex,c in terms):
        l=[0]*3;l[s[1]]=1;l[t]=-v[s[1]]*inv%p;base.append(l)
    assert all(sum(x*y for x,y in zip(l,v))%p==0 for l in base)
    assert len(base)==1
    for a,b in itertools.product(range(4),repeat=2):
        for l in base:
            i=next(i for i,k in enumerate(l)if k);v1=[a,b];v1.insert(i,0)
            v1[i]=-sum(x*y for x,y in zip(l,v1))*pow(l[i],-1,p)%p
            assert eval_f(v1)%p==0
    return base
def linebase(l,p):
    i=next(i for i,k in enumerate(l)if k);v=Matrix.eye(3)
    for j in range(3):v[i,j]=p if i==j else -l[j]*pow(int(l[i]),-1,p)%p
    return v
def gp_matrix(m):return '['+';'.join(','.join(map(str,row))for row in m.tolist())+']'
def matrices():
    q,p=740945129,22713910537;ll=lines(q);mm=lines(p)
    out=[]
    for l in ll:
        b=linebase(l,q)
        for m in mm:
            v=list(Matrix([m])*b); rep=b*linebase(v,p)
            ans=gp(f'A={gp_matrix(rep)};B=A*qflll(A);print(vector(3,i,Vec(B[i,])))');basis=Matrix(ans)
            assert abs(basis.det())==p*q
            out.append(basis)
    return out,[ll,mm]
if __name__=='__main__':
    bs,ls=matrices(); print('lines',ls)
    rec=[]
    for B in bs:
        print(B.tolist()); V=B.inv()
        row=[]
        from sympy import symbols,Poly
        a,b,c=symbols('a b c');ff=Poly(eval_f(B*Matrix([a,b,c])),a,b,c)
        cc=math.gcd(*(int(v)for v in ff.coeffs()));print('content',cc,'new max',max(abs(int(v)//cc)for v in ff.coeffs()))
        out=[int(ff.coeff_monomial(a**i*b**j*c**k))//cc for (i,j,k),_ in terms]
        rec.append(dict(B=[list(map(int,r))for r in B.tolist()],coeff=out,content=cc))
    (HERE/'lattices.json').write_text(json.dumps(dict(lines=ls,models=rec)))
