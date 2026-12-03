#!/usr/bin/env python3
"""Compute more elliptic obstructions for quartet shapes left by the first census."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess


def quotients(k):
    return (
        ('plus_cube', k**3),
        ('plus_four', 4*k),
        ('minus_four', -4*k),
        ('plus_square', k**2),
        ('cubic', -432*k**2),
        ('product', 4*k**4),
    )


def pari_result(gp, c, seconds):
    program = '''{
      E=ellinit([0,COEFF]); R=ellrank(E); upper=R[2]; ordtors=0; matching=0;
      if(upper==0,
        T=elltors(E); ordtors=T[1]; pts=List([[0]]);
        for(i=1,#T[3], previous=Vec(pts); pts=List();
          for(j=1,#previous, for(n=0,T[2][i]-1,
            listput(pts,elladd(E,previous[j],ellmul(E,T[3][i],n))))));
        if(#pts!=ordtors,error("torsion enumeration failed"));
        for(j=1,#pts,Q=pts[j]; if(#Q==2 && Q[1]!=0 && Q[2]!=0,matching++)));
      print([R[1],upper,ordtors,matching])
    }
    '''.replace('COEFF',str(c))
    try:
        p = subprocess.run([gp, '-fq', '-s', '128M'], input=program,
                           text=True, capture_output=True, timeout=seconds)
    except subprocess.TimeoutExpired:
        return 'timeout'
    try:
        return json.loads(p.stdout.strip())
    except ValueError:
        return 'unavailable'


def scan(entry, gp, seconds):
    shape = entry['shape']
    k = sum(a**6 for a in shape)
    assert k == entry['K']
    tests = []
    for name, c in quotients(k):
        result = pari_result(gp, c, seconds)
        tests.append([name, c, result])
        if isinstance(result, list) and result[1] == 0 and result[3] == 0:
            return dict(shape=shape, K=k, tests=tests, excluding_curve=name)
    return dict(shape=shape, K=k, tests=tests, excluding_curve=None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_input = Path(__file__).resolve().parent.parent/'quartet-curves'/'results.jsonl'
    parser.add_argument('--input', type=Path, default=default_input)
    parser.add_argument('--gp', default='gp')
    parser.add_argument('--timeout', type=float, default=6)
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    with args.input.open() as file:
        entries = [row for line in file if not (row:=json.loads(line))['excluded']]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for result in pool.map(lambda row: scan(row,args.gp,args.timeout), entries):
            print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
