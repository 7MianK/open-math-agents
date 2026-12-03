from pathlib import Path
import sys,json
from math import prod
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'r9-survivor-points'))
from isogeny import eisenstein_side
S=2451910157011021615957946
D=2438846590886845507798417
f=4853
ps=[2,13,17,29,37,61,277,1409,7537,1663681,6060928669,14134868843801]
d=S*D
assert S-D==f**6 and d==prod(ps)*17*29
if __name__=='__main__':
    cs,failed=eisenstein_side(d,ps)
    payload=dict(d=d,classes=cs,failed=failed)
    (ROOT/'eisenstein.json').write_text(json.dumps(payload,separators=(',',':'))+'\n')
    print('classes',len(cs),'rejects',failed)
