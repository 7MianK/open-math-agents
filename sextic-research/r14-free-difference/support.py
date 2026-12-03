"""Exact thresholds in the unbounded degree-three support certificate."""
import json
from differences import iroot
H=1000
rows=[]
for d,loss in ((100000,3),(130000,6)):
    m=2+iroot(4*(H*d)**6//6,5)
    assert 6*(m-1-1)**5 <= 4*(H*d)**6 < 6*(m-1)**5
    assert d**6>6*loss*m**3
    rows.append(dict(d=d,maximum_loss=loss,strict_integer_upper_for_U=m,
                     lhs=d**6,rhs=6*loss*m**3))
print(json.dumps(rows,indent=2))
