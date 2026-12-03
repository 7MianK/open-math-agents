"""Certify extra Mordell points and test both signs and real/3-adic disks on the diagonal cubic."""
from recover import *
from collections import Counter
def main():
    data=json.loads((ROOT/'screened.json').read_text())
    meta=json.loads((ROOT/'three-cover-models.json').read_text())
    found={};stats=Counter()
    for l in (ROOT/'three-points.txt').read_text().splitlines():
        j,u,v,w=map(int,l.split());i,a,b,c,*_=meta[j];row=data[i];k,A,B,F,s,t,vv,_=row
        assert a*u**3+b*v**3==c*w**3 and a*b*c==k
        P=(Q(-4*a*b*u*v,w**2),Q(4*a*b*(a*u**3-b*v**3),w**3))
        assert P[1]**2==P[0]**3+16*k*k
        if i in found:continue
        O=original(row,Q(1),Q(-1))
        cert=independent(row,O,P);stats['all']+=1
        if not cert:continue
        found[i]=dict(j=j,point=[u,v,w],coefficients=[a,b,c],data=test(row,[0,0,0,[vec(P)]]))
    (ROOT/'viable-jumps.json').write_text(json.dumps(found,separators=(',',':'))+'\n');print('checked',stats,'independent',list(found))
    for i,r in found.items():print(data[i][:4],r['data']['positive_local3'],r['data']['sample'],flush=True)
if __name__=='__main__':main()
