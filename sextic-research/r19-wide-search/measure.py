import json
import os
import resource
import subprocess
import sys
import time
name=sys.argv[1]
t=time.monotonic()
with open(name+'.out','w') as f:
    subprocess.run(sys.argv[2:],stdout=f,check=True)
r=resource.getrusage(resource.RUSAGE_CHILDREN)
with open(name+'.time','w') as f:
    print(json.dumps({'user_cpu_s':r.ru_utime,'system_cpu_s':r.ru_stime,'wall_s':time.monotonic()-t,'max_rss_KiB':r.ru_maxrss}),file=f)
