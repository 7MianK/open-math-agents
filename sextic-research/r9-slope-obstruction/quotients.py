"""Try exact rank bounds on the two Mordell quotients. A timeout conveys no bound."""
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys

N=131944506981915861938433
def check(row):
    a,b,tag,constant=row
    code=f'default(parisizemax,2^29);\nE=ellminimalmodel(ellinit([0,{constant}])); print(E[1..5]); print(ellrank(E)); quit\n'
    try:
        result=subprocess.run([sys.argv[1],'-fq'],input=code,capture_output=True,text=True,timeout=int(sys.argv[2]))
        return (a,b,tag,result.stdout.strip(),result.stderr.strip())
    except subprocess.TimeoutExpired as error:
        return (a,b,tag,'timeout',error.stdout)
rows=[]
for a,b in ((21,8),(24,13)):
    L=2*N*b*b
    C=a*a+2*b*b
    rows.extend([(a,b,'positive',-L*L*C),(a,b,'negative',L*C*C)])
with ThreadPoolExecutor(max_workers=4) as pool:
    for result in pool.map(check,rows):
        print(result)
