"""Count lattice points by signed Euclidean floor sums, separately from line slicing."""
from plane_lines import gp,intervals
from lattice import floor_sum
from itertools import product
from math import prod
n=16829761372931924273
z=30000000000000
ps=[740945129,22713910537]
rr=gp('f=2*x^3+30*x^2+30*x+3;'+''.join(f'print(Vec(lift(polrootsmod(f,{p}))));' for p in ps))
rows=[]
for a,b in product(*rr):
    m=prod(ps);r=a+ps[0]*((b-a)*pow(ps[0],-1,ps[1])%ps[1])
    # For 1<=v<=Z the number of u=r*v mod m in [-Z,Z] is
    # floor((Z-r*v)/m)-floor((-Z-1-r*v)/m).
    count=floor_sum(z,m,-r,z-r)-floor_sum(z,m,-r,-z-1-r)
    by_slicing=sum(l[-1] for l in intervals(m,r,z))
    assert by_slicing==count
    rows.append([r,count])
print(rows)
assert sum(c for r,c in rows)==320860153
