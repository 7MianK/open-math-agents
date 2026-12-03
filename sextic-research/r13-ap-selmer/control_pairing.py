"""A planted rational point in a nontrivial Cassels radical."""
import json
import subprocess
from batch import HERE,GP
from pairing import calc
d,z,n=2948,3955,112028217989031960936203
assert (z-d)**6+z**6+(z+d)**6==n
cmd=f'read("filter.gp");n={n};a=groupclasses(n,2,rr);b=groupclasses(n,3,6/rr);print(select(i->nfeltissquare(nf,(3*n*({z}/{d})^2-6*n/rr)/b[i+1]),[0..#b-1]));\n'
p=subprocess.run([GP,'-fq','-s','128M'],cwd=HERE,input=cmd,text=True,capture_output=True)
assert not p.stderr
actual=json.loads(p.stdout)
proof=calc(n,3)
assert proof['matched'] and actual==[5] and proof['radical']==[0,5]
out=dict(N=n,shape=[d,z,1],actual=actual[0],pairing=proof)
(HERE/'control-pairing.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
print(n,actual,proof['radical'])
