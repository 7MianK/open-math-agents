B=eval(getenv("RATIO_HEIGHT"));H=eval(getenv("SCALE_HEIGHT"));
for(b=1,B,for(a=1,b,if(gcd(a,b)!=1,next);D=a^6+b^6;L=hyperellratpoints(1-D*x^6,H);for(i=1,#L,if(L[i][1]>0&&L[i][2]>0,print([a,b,L[i]])))))
