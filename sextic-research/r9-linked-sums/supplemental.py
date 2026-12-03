from pathlib import Path
from sympy import integer_nthroot
from height import crt_roots
from wheel import scan
import argparse,json,time
p=argparse.ArgumentParser();p.add_argument('bound',type=int);a=p.parse_args()
s=10824753654794;d=s-1;roots=crt_roots(d,s,((2,1),(397,1),(1237,1),(11021173,1)));t=time.monotonic();counts,hits=scan(a.bound,s,d,1,roots)
out=dict(height=a.bound,weighted_base=int(integer_nthroot(d,6)[0]),residue_classes=len(roots),pairs_in_boxes=counts[0],pass_all_windows=counts[1],exact_roots_tested=counts[2],hits=hits,seconds=round(time.monotonic()-t,3));Path(__file__).with_name(f'supplemental-{a.bound}.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
