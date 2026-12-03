"""Exact positive lifts on explicit points of each new quartic and their torsion translates."""
from pathlib import Path
import json,sys,math,subprocess
from census import HERE
sys.path.append(str(HERE.parent/'r9-cube-slope'))
from run import source
def run():
    S=source();models=sorted(HERE.glob('quartic-*-*-*.json'))
    src=(HERE.parent/'r9-cube-slope'/'group.gp').read_text()
    src=src[:src.index('{\ncheck_point')]
    src+='Ns='+str([n for n,c in S])+';init_masks();\n'
    src+='''
{
scan(a,b,d,pts)=
my(A=9*d*a^2,B=6*d*a^4,C=A*d*(a^6+32*b^6),E=ellinit([0,B,0,C,0]),T=[0,0],count=0,lift=0,pos=0,big=0,passed=0,hits=List(),x,y,f,den,r,mask,u,c,Q);
for(i=1,#pts,if(!ellisoncurve(E,pts[i]),error("off curve")));
for(i=1,#pts,for(n=0,100,for(j=0,1,
 count++; Q=elladd(E,ellmul(E,pts[i],n),ellmul(E,T,j));if(#Q==1||Q[1]==0,next);
 if(!issquare(Q[1]/A,&c),next);lift++;if(c>=a,next);pos++;
 x=(a-c)/(2*b);y=(a+c)/(2*b);den=lcm(denominator(x),denominator(y));x*=den;y*=den;
 big=max(big,logint(abs(numerator(c)),10)+1);mask=2^#Ns-1;
 for(k=1,#moduli,my(m=moduli[k]);r=((x%m)^6+(y%m)^6+(den%m)^6)%m;mask=bitand(mask,masks[k][r+1]);if(!mask,break));
 if(mask,passed++;f=x^6+y^6+den^6;for(k=1,#Ns,if(bittest(mask,k-1)&&f%Ns[k]==0&&ispower(f/Ns[k],6,&u),listput(hits,[k,i,n,j,x,y,den,u]))));
)));
return([count,lift,pos,big,passed,Vec(hits)]);
};
'''
    for f in models:
        z=json.loads(f.read_text());d,a,b=z['row'][:3];pts=z['points'];P=z['P']
        # Replace duplicated opposite point by a single orientation.
        if all(P[0]!=w[0] for w in pts):pts.append(P)
        Ptext='['+','.join('['+','.join(f'{n}/{b}' for n,b in w)+']' for w in pts)+']'
        src+=f'print([{d},{a},{b},scan({a},{b},{d},{Ptext})]);\n'
    process=subprocess.run(['/tmp/sextic-pari/usr/bin/gp','-fq','-s','96M'],input=src,text=True,capture_output=True,check=True)
    assert not process.stderr,process.stderr
    rr=list(map(json.loads,process.stdout.splitlines()));assert len(rr)==len(models)
    (HERE/'positive.json').write_text(json.dumps(rr,separators=(',',':'))+'\n')
    print([sum(r[3][i] for r in rr) for i in [0,1,2,4]],max(r[3][3] for r in rr),sum(len(r[3][-1]) for r in rr))
if __name__=='__main__':run()
