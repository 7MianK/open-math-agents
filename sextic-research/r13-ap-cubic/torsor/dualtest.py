import json,itertools
data=list(map(json.loads,open('dualtest.jsonl')));ps=data[0][1];C=3**2*5**2*17**2*22713910537
blocks=[]
for p in (2,3,5,17,22713910537):
    gs=[r for r in ps if r[0]==p];e=0;t=C
    while t%p==0:t//=p;e+=1
    if p==22713910537:blocks.append([(1,0)]);continue
    mat,terms=next((a,b)for _,q,a,b in data[1:]if q==p)
    opts=[]
    for v in itertools.product(range(3),repeat=len(gs)):
        if (sum(z[2]*u for z,u in zip(gs,v))-e)%3:continue
        if any(all(c[0]in(-1,u)for c,u in zip(chart,v))for chart in terms):opts.append(v)
    blocks.append(opts)
z=[sum(k,())+units for k in itertools.product(*blocks)for units in itertools.product(range(3),repeat=1)]
print('local ideal allocations',list(map(len,blocks)),len(z))
_,_,basis,pats=data[2];res=[]
for s in z:
    local=s[3:5]
    logs=[[sum(w[k]*u for w,u in zip(matrix,s))%3 for k in range(len(mods))]for mods,h,matrix in basis]
    if any(all(val==-1 or (val==e and all((x-y-k*h)%3==0 for x,y,h in zip(v,w,ent[1])))for (val,v),e,w,ent in zip(pt,local,logs,basis)) for pt in pats for k in range(3)):res.append(s)
print('after wild3',len(res),res[:2])
