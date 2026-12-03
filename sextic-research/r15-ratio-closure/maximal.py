"""Complete top-layer sieve for five independently selected positive sixth powers."""
from collections import defaultdict,Counter
from pathlib import Path
from closure import factor,ROOT
import sys,json

def solve(rows):
    groups=defaultdict(list)
    for i,(a,b,m,src) in enumerate(rows):
        if b>1:groups[factor(b)[-1]].append(i)
    hits=set();stat=Counter()
    for (p,e),indices in sorted(groups.items()):
        n=len(indices);mod=p**6
        rr=[rows[i] for i in indices]
        mask=[r[2] for r in rr]
        val=[pow(a*pow(b//p**e,-1,mod),6,mod) for a,b,m,_ in rr]
        one=[{} for _ in range(8)];two=[{} for _ in range(8)]
        def push(dic,z,code):
            v=dic.get(z)
            if v is None:dic[z]=code
            elif isinstance(v,int):dic[z]=[v,code]
            else:v.append(code)
        for i in range(n):
            push(one[mask[i]],val[i],i)
            for j in range(i,n):
                if mask[i]&mask[j]:continue
                z=(val[i]+val[j])%mod;push(two[mask[i]|mask[j]],z,i*n+j)
                if not z:hits.add((p,e,(indices[i],indices[j]),mask[i]|mask[j]))
        def match(A,B,total,anchor,first_two,m):
            if not A or not B:return
            for z,I in A.items():
                J=B.get((total-z)%mod)
                if J is None:continue
                for i in ([I] if isinstance(I,int) else I):
                    for j in ([J] if isinstance(J,int) else J):
                        ii=divmod(i,n) if first_two else (i,)
                        jj=divmod(j,n)
                        row=tuple(sorted(indices[k] for k in ii+jj+anchor))
                        hits.add((p,e,row,m))
        for a in range(8):
            for b in range(8):
                if a&b:continue
                match(one[a],two[b],0,(),False,a|b)
                if a<=b:match(two[a],two[b],0,(),True,a|b)
        for i in range(n):
            if not mask[i]&4:continue
            target=7^mask[i]
            for a in range(4):
                b=target^a
                if a&mask[i] or a>b:continue
                if len(two[a])>len(two[b]):left,right=two[b],two[a]
                else:left,right=two[a],two[b]
                match(left,right,(-val[i])%mod,(i,),True,7)
        stat['lattices']+=1;stat['ratios']+=n
    return sorted(hits),stat

if __name__=='__main__':
    name=sys.argv[1];rows=json.load((ROOT/f'{name}.json').open());h,s=solve(rows)
    (ROOT/f'{name}-top.json').write_text(json.dumps(h,separators=(',',':'))+'\n')
    print(dict(s),len(h),Counter(len(t[2]) for t in h),Counter(t[0] for t in h).most_common(12))
