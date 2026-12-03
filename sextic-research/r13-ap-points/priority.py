"""Rank-check the simultaneous infrastructure and construct the surviving actual twist list."""
import json
from pathlib import Path
from field_data import ROOT, gp
def readlines(f):return [json.loads(v) for v in f.read_text().splitlines()]
def main():
    ap=ROOT.parent
    unit={r[1] for f in ['first','rest'] for r in readlines(ap/f'r13-ap-cubic/{f}.jsonl') if r[-1]}
    sel={r['i']:r for r in readlines(ap/'r13-ap-selmer/census.jsonl') if r['remaining'] and r['N'] in unit}
    data=json.loads((ROOT/'fields.json').read_text())['rows']
    ns=[(i,data[i][0],data[i][1]) for i in sel]
    src=''.join(f'E=ellinit([0,30*{k},0,{30*m}*{k}^2,{6*m}*{k}^3]);T=ellrankinit(E);v=ellrank(T,0);print([bnfcertify(T[3][1]),v[1..3],elltors(E)[1],#v[4]]);\n' for i,n,k in ns for m in (2,3))
    ranks=gp(src);out=[]
    for j,(i,n,k) in enumerate(ns):
        pair=ranks[2*j:2*j+2]
        assert all(q[0]==1 for q in pair)
        out.append(dict(i=i,N=n,FAB=data[i][2],rank=pair,labels=sel[i]['remaining'],excluded=any(q[1][1]==0 and q[2]==1 for q in pair)))
    (ROOT/'priority.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    both=[q for q in out if all(r[1][0]>0 for r in q['rank'])]
    alive={q['i']:q['labels'] for q in out if not q['excluded']}
    (ROOT/'priority-labels.json').write_text(json.dumps(alive)+'\n')
    print('combined',len(out),'rank ruled',len(out)-len(alive),'nonzero ranks certified on both',[(q['i'],q['FAB'],q['rank']) for q in both])
if __name__=='__main__':main()
