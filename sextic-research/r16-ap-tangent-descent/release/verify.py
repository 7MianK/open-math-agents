"""Reconstruct every simultaneous image of the 27 projected S-unit generators."""
from ast import literal_eval
from pathlib import Path
from itertools import combinations

data = [{}, {}, {}]
for line in Path("arithmetic.txt").read_text().splitlines():
    kind, tail = line.split(" ",1)
    if kind == "field": continue
    tag, p, *rest = literal_eval(tail)
    data[tag].setdefault(p,{})[kind] = rest

for twist, records in enumerate(data):
    ps=sorted(records)
    assert ps==[2,3,7,13,17,19,23,37,41,43,193]
    def all_codes(ps):
        columns=[0]*27
        width=0
        for p in ps:
            n,dim,local=records[p]["cols"]
            assert len(local)==27 and dim==15
            columns=[a+(b<<width) for a,b in zip(columns,local)]
            width+=n
        basis=[]
        pivots={}
        for j,c in enumerate(columns):
            while c.bit_length() in pivots: c^=pivots[c.bit_length()]
            if c:
                pivots[c.bit_length()]=c
                basis.append(j)
        return basis
    basis=all_codes(ps)
    assert len(basis)==15
    num=1<<len(basis)
    full=(1<<num)-1
    masks={}
    for p in ps:
        n,dim,columns=records[p]["cols"]
        depth,nodes,values=records[p]["allowed"]
        allowed=set(values)
        words=[0]
        for j in basis: words+= [w^columns[j] for w in words]
        masks[p]=int.from_bytes(bytes(sum((words[i+k] in allowed)<<k for k in range(8)) for i in range(0,num,8)),"little")
    live=full
    print(f"twist {twist}, columns {len(basis)}, basis {basis}")
    for p in sorted(ps,key=lambda p:masks[p].bit_count()):
        last=live.bit_count()
        live &= masks[p]
        print(f"p={p:2}  {last:5} -> {live.bit_count():5}")
    if not twist:
        assert live==0
        def excludes(subset):
            mask=full
            for p in subset: mask &= masks[p]
            return mask==0
        for size in range(1,len(ps)+1):
            hit=next((sub for sub in combinations(ps,size) if excludes(sub)),None)
            if hit:
                print("One smallest obstructing subset:",hit)
                break
    else:
        assert live
        actual=[0]
        for j in basis:
            word=tuple(records[p]["cols"][2][j] for p in ps)
            if len(actual)==1 and actual[0]==0: actual=[(0,)*len(ps)]
            actual.extend(tuple(a^b for a,b in zip(w,word)) for w in actual[:])
        plant=tuple(records[p]["planted"][0] for p in ps)
        number=actual.index(plant)
        assert live >> number & 1
        print(f"planted global label {number} retained")
