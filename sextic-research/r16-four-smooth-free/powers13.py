from scan import Search
import sys,time
def run(n):
    st=time.monotonic();S=Search(13**n)
    for e in range(1,n+1):
        F=13**e;before=S.stats['passed coupled unit masks']
        sol=S.check(F,1,F-1)
        print('exponent',e,'F',F,'residuals',S.stats['passed coupled unit masks']-before,'solutions',sol,flush=True)
    print('counts',dict(S.stats),'time',round(time.monotonic()-st,2))
if __name__=='__main__':run(int(sys.argv[1]))
