from search import *
import sys
def six(row, ctrl=None, limit=101, with_states=False):
    n=row['N'];path=WORK/'sixth-cache'/(str(n)+'-wild'+('' if limit==101 else '-'+str(limit)))
    if path.exists() and not ctrl:raw=json.loads(path.read_text())
    else:
        src=f'N={n};\n'+(HERE/'sixth.gp').read_text().replace('forprime(q=5,101,','forprime(q=5,'+str(limit)+',')+(HERE/'sixthwild.gp').read_text()
        proc=subprocess.run([GP,'-fq','-s','160M'],input=src,text=True,capture_output=True,timeout=100)
        if proc.stderr:raise IOError(proc.stderr[:900])
        raw=list(map(json.loads,proc.stdout.splitlines()))
        if not ctrl:path.write_text(json.dumps(raw))
    tag,na,ideals,signs=raw[0];assert tag=='six'
    states=[(j,u)for j in range(na)for u in product(range(6),range(6),range(2),range(2))
            if all(a*prod(b**e for b,e in zip(uu,u))==1 for a,uu in zip(signs[j],zip(*signs[na:])))]
    count=len(states);stages=[]
    for tag,q,mods,basis,patterns in (r for r in raw[1:]if r[0]=='wild'):
        good=set(map(tuple,patterns))
        states2=[(i,u)for i,u in states if tuple((basis[i][k]+sum(v*b[k] for v,b in zip(u,basis[na:])))%m for k,m in enumerate(mods))in good]
        if len(states2)!=len(states):stages.append(['wild'+str(q),len(states2)])
        states=states2
    for _,q,bad,cols,patterns in (r for r in raw[1:]if r[0]=='loc'):
        if not states:break
        def works(state):
            j,u=state
            logs=[(ls[j]+sum(e*x for e,x in zip(u,ls[na:])))%m for m,g,k,ls in cols]
            for vals in patterns:
                if bad and any((v==-1)!=bool(ideals[j][k-1])for v,(_,g,k,ls)in zip(vals,cols)):continue
                if any(all(v==-1 or (a-v-2*h*g)%m==0 for a,v,(m,g,k,ls) in zip(logs,vals,cols))for h in range(3)):return True
            return False
        new=[s for s in states if works(s)]
        if len(new)!=len(states):stages.append([q,len(new)])
        states=new
    if ctrl:
        d,z=ctrl
        prep=(HERE/'sixth.gp').read_text().split('rat6(q)=')[0]
        cmd=f'N={n};\n'+prep+f'\nYY=varhigher("YT",x); A=({2*d*d}-{z*z}*x)/dd; matches=0;\n'
        for j,u in states:
            cmd+=f'B=gs[{j+1}]*prod(i=1,4,us[i]^{list(u)}[i]);r=nfroots(K,YY^6-A/B);if(#r,if(r[1]^6!=A/B,error("incorrect sixth root"));matches++);\n'
        cmd+='print(matches);\n'
        proc=subprocess.run([GP,'-fq'],input=cmd,text=True,capture_output=True)
        assert not proc.stderr and proc.stdout.splitlines()[-1]=='1',(ctrl,states,proc.stderr,proc.stdout[-100:])
    return [label(row),n,na,count,stages,states if with_states else len(states)]
from math import prod
if __name__=='__main__':
    (WORK/'sixth-cache').mkdir(exist_ok=True)
    for entry in sys.argv[1:]:
        idx=int(entry);print(json.dumps([idx,six(ROWS[idx])]),flush=True)
