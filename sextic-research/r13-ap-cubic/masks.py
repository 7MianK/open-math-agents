from sixth import *
from functools import cache
@cache
def support_roots(p):
    out=subprocess.run([GP,'-fq'],input=f'print(Vec(lift(polrootsmod(2*x^6+30*x^4+30*x^2+3,{p}))));\n',text=True,capture_output=True)
    assert not out.stderr
    return json.loads(out.stdout)
def directions(idx,limit=1500):
    row=ROWS[idx]; n=row['N'];res=six(row,limit=limit,with_states=True);states=res[-1]
    f=WORK/'sixth-cache'/(str(n)+'-wild-'+str(limit));raw=json.loads(f.read_text());na,ideals=raw[0][1:3]
    result=[{}for s in states]
    for _,p,bad,cols,patterns in (r for r in raw if r[0]=='loc'):
        if bad:
            td=support_roots(p)
        else:
            sixset={n*pow(k,6,p)%p for k in range(p)}
            td=[t for t in range((p+1)//2)if (2*t**6+30*t**4+30*t*t+3)%p in sixset]
            if 2%p in sixset:td.append(-1)
        assert len(td)==len(patterns)
        for k,(j,u)in enumerate(states):
            ar=set();logs=[(ls[j]+sum(e*x for e,x in zip(u,ls[na:])))%m for m,g,ii,ls in cols]
            for t,vs in zip(td,patterns):
                if bad and any((v==-1)!=bool(ideals[j][ii-1])for v,(_,g,ii,ls)in zip(vs,cols)):continue
                if any(all(v==-1 or (a-v-2*h*g)%m==0 for a,v,(m,g,ii,ls)in zip(logs,vs,cols))for h in range(3)):
                    ar.add(t)
                    if not bad and t!=-1: ar.add(-t%p)
            assert ar
            result[k][p]=sorted(ar)
    return result
if __name__=='__main__':
    for idx in (45,2893):
        ds=directions(idx)
        (WORK/('masks-'+str(idx)+'.json')).write_text(json.dumps(ds))
        for s in ds:
            q=sorted((len(v),-p,v[:4])for p,v in s.items())[:13]
            print(idx,q)
