"""Replay every saved certificate on the independent arithmetic verifier."""
import json,sys
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'r13-free-pair/audit'))
import front,middle,last
for name in sys.argv[1:]:
    with TemporaryDirectory() as tmp,ExitStack() as stack:
        base=Path(tmp)
        front.ROOT=middle.ROOT=last.ROOT=base
        copyfile(root/f'targets-{name}.txt',base/f'targets-{name}.txt')
        files=[stack.enter_context((base/f'{prefix}-{name}.jsonl').open('w')) for prefix in ['descent','factor-split','joint']]
        for line in (root/f'certificates-{name}.jsonl').open():
            d=json.loads(line);t=[d['f'],d['e'],0,0,d['n']];first={'target':t,'fac':d['factors']}
            if 'inert' in d:first['inert']=d['inert']
            else:first['classes']=d['gaussian']
            print(json.dumps(first),file=files[0])
            if 'rational_factors' in d:
                rows=d['rational_factors']
                print(json.dumps([t,[r[:3] for r in rows]]),file=files[1])
                deeper=[[a,b,x,y] for a,b,reason,x,y in (r for r in rows if len(r)==5)]
                if deeper:print(json.dumps([t,deeper]),file=files[2])
        for stream in files:stream.flush()
        print(name);front.run(name);middle.run(name);last.run(name)
