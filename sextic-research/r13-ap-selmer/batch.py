"""Run certified simultaneous AP double descent, keeping independent row records."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
GP = os.environ.get("GP") or shutil.which("gp") or "/tmp/sextic-pari/usr/bin/gp"
SOURCE = HERE.parent / "r12-ap-reverse/root-survivors.json"

def run(job):
    i, n = job
    cmd = f'read("filter.gp");print(one({n}));\n'
    try:
        p = subprocess.run([GP, "-fq", "-s", "128M"], input=cmd, text=True,
                           cwd=HERE, capture_output=True, timeout=50)
        if p.returncode or p.stderr:
            raise RuntimeError(p.stderr.strip())
        pn, n1, n2, start, cuts, live, pairs = json.loads(p.stdout)
        assert pn == n and start == len(pairs) and len(live) <= start
        return dict(i=i,N=n,sizes=[n1,n2],global_pairs=pairs,cuts=cuts,remaining=live)
    except Exception as exc:
        return dict(i=i,N=n,error=str(exc))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()
    path=HERE/"census.jsonl"
    existing={json.loads(l)["i"] for l in path.read_text().splitlines()} if path.exists() else set()
    data=json.loads(SOURCE.read_text())
    todo=[(i,r["N"]) for i,r in enumerate(data[:args.limit]) if i not in existing]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool, path.open("a",buffering=1) as fp:
        for row in pool.map(run,todo):
            fp.write(json.dumps(row,separators=(",",":"))+"\n")

if __name__=="__main__":main()
