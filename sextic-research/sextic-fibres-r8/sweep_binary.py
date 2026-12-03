"""Certify or retain every locally possible fixed-coordinate fiber."""
import json
import sys
from pathlib import Path
ROOT=Path(__file__).parent.resolve()
sys.path[:0]=[str(ROOT.parent/'distinct-ratios'/'quotients'),str(ROOT.parent/'linear-seeds')]
from all_residuals import test
from descent import run as split

def screen(rows):
    out=[]
    left=[]
    for row in rows:
        r=row['residual']
        factors={int(p):e for p,e in row['factors'].items()}
        g=test(r,list(factors),list(factors.values()))
        if g['reason']=='survives':
            left.append(dict(rhs=row['h'],bases=[row['q']],normalized_residual=r,factorization=factors))
        out.append(dict(h=row['h'],q=row['q'],residual=r,gaussian=g))
    rest={r['residual']:r for r in split(left,False)}
    for row in out:
        if row['residual'] in rest:
            row['cyclotomic']=rest[row['residual']]
    return out

if __name__=='__main__':
    j=json.loads((ROOT/'coordinate-13.json').read_text())
    print(json.dumps(screen(j['locally_soluble']),separators=(',',':')))
