from identities import *
from functools import reduce
from operator import xor
def run():
 g=[ast.literal_eval(l)[1] for l in (source/'second-good.txt').read_text().splitlines() if l.startswith('["good"')]
 b=[ast.literal_eval(l) for l in (source/'second-val.txt').read_text().splitlines() if l.startswith('["val"')]
 local={p:(v,a) for p,f,v,a in g};local.update({p:(v,a) for _,p,v,a in b})
 cert=[]
 for p,m in [(23,2),(103,3),(5,3),(3391,1),(740945129,3)]:
  v,a=local[p];w=sum(((z&m).bit_count()%2)<<i for i,z in enumerate(v));h={(z&m).bit_count()%2 for z in a};assert len(h)==1
  cert.append([p,m,w,h.pop()])
 assert reduce(xor,(r[2] for r in cert))==0 and reduce(xor,(r[3] for r in cert))==1
 # Each of the five constraints matters.
 for i in range(5):
  assert any(all((g&w).bit_count()%2==t for j,(_,_,w,t) in enumerate(cert) if i!=j) for g in range(1<<16))
 (root/'parity.json').write_text(json.dumps(cert,separators=(',',':'))+'\n');print(cert)
if __name__=='__main__':run()
