import json,subprocess,sys
from pathlib import Path
height,gp=sys.argv[1:]
rows=[json.loads(line) for line in Path(f'bad-support-{height}.jsonl').read_text().splitlines()]
norms={row[3]:row[4] for row in rows}
src=Path('classes.gp').read_text()+''.join(f'classes({n},{fac});\n' for n,fac in norms.items())
with open(f'classes-{height}.jsonl','w') as fh:
    r=subprocess.run([gp,'-fq','-s','128M'],input=src,text=True,stdout=fh,stderr=subprocess.PIPE,check=True)
assert not r.stderr,r.stderr
assert len(Path(f'classes-{height}.jsonl').read_text().splitlines())==len(norms)
