"""Use p-adic point arithmetic to find candidate directions, then verify witnesses over Q."""
from recover import *
from seeds import GP
from itertools import product
import subprocess
def run(directory,idx):
    row=json.loads((directory/'screened.json').read_text())[idx];k,_,_,f,S,T,c,_=row
    cert=json.loads((directory/'viable-jumps.json').read_text())[str(idx)]['data']
    P,R=point(cert['marked']),point(cert['additional'])
    def formal(A):return '['+','.join(str(t)+'+O(3^110)' for t in A)+']'
    program=f'''E=ellinit([0,{16*k*k}]+vector(2,i,O(3^110)));P={formal(P)};Q={formal(R)};K={4*k};S={S};T={T};
six(x)=my(e=valuation(x,3)); e%6==0 && lift(x/3^e)%9==1;
pp=vector(33,i,ellmul(E,P,1+3*(i-17)));qq=vector(33,i,ellmul(E,Q,3*(i-17)));
for(i=1,33,for(j=1,33,Z=elladd(E,pp[i],qq[j]);if(#Z==1,next);y=Z[2];if(six(T/S*(y-K)/(y+K)) && six(2*K*T/(y+K)),print([1+3*(i-17),3*(j-17)]))));
'''
    data=subprocess.run([GP,'-fq'],input=program,text=True,capture_output=True,check=True)
    assert not data.stderr,data.stderr
    viable=sorted((json.loads(s) for s in data.stdout.splitlines()),key=lambda ij:sum(abs(z) for z in ij))
    outputs=[]
    for i,j in viable[:25]:
        Z=add(mul(i,P),mul(j,R)); sol=inverse(row,Z)
        assert sol and all(local3_square(z) for z in sol)
        if min(sol)>0:
            outputs.append([i,j,vec(sol)]);break
    out=dict(seed=cert['seed'],count_local=len(viable),first=viable[:15],positive=outputs)
    (directory/'positive-direction.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(idx,len(viable),[(i,j) for i,j,v in outputs])
if __name__=='__main__':
    run(ROOT,47);run(ROOT/'breadth1000',1105)
