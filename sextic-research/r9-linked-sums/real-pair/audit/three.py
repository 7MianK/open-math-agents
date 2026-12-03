"""Derive the three linear equations directly from angular-unit cube characters."""
from verify import *

def linear_table(rows):
    total=[0]*8
    expected={31:(1,0,0,0,1,0,1,1),277:(2,0,0,1,1,2,0,1),6060928669:(2,0,0,2,1,1,2,1)}
    for p,c in rows.items():ideal_support(p,c,S,RAM)
    for q in expected:
        rr=roots(S,q)
        pattern=local_patterns(S,D,q)
        assert len(pattern)==1
        target,second=next(iter(pattern))
        assert target==second
        constant=0; coefficients=[]
        angular=[]
        for p,e in zip(PS,ES):
            v=[unit_power(rows[p],S,q,r) for r in rr]
            if p==q:assert [w%3 for w,_ in v]==[1,0]
            u,v=[code(t,q)for _,t in v];angular.append((u,v))
            constant+=2*e*(u+v)
            coefficients.append(2*e*(u-v))
        unit=[code(unit_power(rows[1],S,q,r)[1],q)for r in rr]
        assert sum(unit)%3==0 and unit[0]
        if q in PS:
            idx=PS.index(q)
            coefficients[idx]-=constant-target
        else:assert (constant-target)%3==0
        coefficients.append(unit[0])
        co=tuple(v*pow(unit[0],-1,3)%3 for v in coefficients)
        assert co==expected[q]
        total=[(x+y)%3 for x,y in zip(total,co)]
        print(q,'roots',rr,'angular characters',angular,'unit',unit)
        print('constant',constant%3,'target',target,'linear row',co)
    assert total==[2,0,0,0,0,0,0,0]
    print('Sum modulo 3',total,'forces s_13 = 0, while s_13 is +1 or -1.')
if __name__=='__main__':
    rows={p:(a,b) for p,a,b in map(json.loads,(HERE/'representatives.jsonl').read_text().splitlines())}
    linear_table(rows)
