"""A rational 2-torsion Kummer character at the dyadic place for both quotients."""
import json
import subprocess
from sieve import GP
from ramified import val

def roots(pol,p,prec):
    expr='+'.join(f'{v}*x^{i}' for i,v in enumerate(pol))
    r=subprocess.run([GP,'-fq'],input=f'print(Vec(lift(polrootspadic({expr},{p},{prec}))));\n',capture_output=True,text=True)
    assert not r.stderr
    return json.loads(r.stdout)

def sig(n,prec):
    if not n: return None
    v=(n&-n).bit_length()-1
    if v+3>prec:return None
    unit=n>>v
    return ((v%2)<<2)|((unit%8-1)//2)
def homogeneous(coeff,c,h,k):
    return sum(a*c**i*h**(k-i) for i,a in enumerate(coeff))

def run(row,M=12):
    a,b,n=(row[k] for k in ('a','b','N'))
    q=a**6+32*b**6;k=32*n
    pols=[[q,15*a**4,15*a*a,1],[q*q,15*a*a*q,15*a**4,1]]
    P=M+50
    rs=[roots(poly,2,P) for poly in pols]
    assert [len(bb) for bb in rs]==[1,1]
    roots1,roots2=rs[0][0],rs[1][0]
    traces=[]
    labels=[]
    for cv,rr in zip(row['curves'],(roots1,roots2)):
        local=[0]
        ts=[]
        for H,A,B in cv['covers']:
            for t in range(500):
                h=val(H,t)
                if sig(h,P)!=0:continue
                u=val(A,t)-h*k*rr
                char=sig(u,P)
                if char is None:continue
                local.extend([x^char for x in local]);ts.append(t);break
            else: raise ArithmeticError('no dyadic specialization')
        labels.append(local);traces.append(ts)
    # Every primitive pair uses (c,1) or the disjoint (1,h) with h even modulo 2^M.
    allowed=set();cclasses=set(); stats=[0,0]
    for c,h in [(c,1) for c in range(2**M)]+[(1,h) for h in range(0,2**M,2)]:
        f=homogeneous([q,0,15*a**4,0,15*a*a,0,1],c,h,6)
        low=f%(2**M)
        if low:
            v=(low&-low).bit_length()-1;vk=(k&-k).bit_length()-1
            if (v-vk)%6:continue
            common=min(3,M-v)
            if (f>>v)%(1<<common)!=(k>>vk)%(1<<common):continue
        stats[0]+=1
        # Strip k before artificial modulo 2^M loss of precision.
        sx=sig(c*c-roots1*h*h,M)
        sy=sig(q*h*h-roots2*c*c,M)
        sk=sig(k,P)
        local={(i,j) for i,x in enumerate(labels[0]) for j,y in enumerate(labels[1])
               if (sx is None or (sk^sx)==x) and (sy is None or (sk^sy)==y)}
        if local:
            stats[1]+=1
            cclasses.add((c%64,h%64))
        allowed.update(local)
    return dict(allowed=sorted(allowed),labels=labels,specializations=traces,stats=stats,c_h_mod64=sorted(cclasses),precision=M,roots=rs)
if __name__=='__main__':
    print(json.dumps(run(json.load(open('seed3.json'))),separators=(',',':')))
