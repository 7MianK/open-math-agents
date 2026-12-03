N=4290108527655447713747049;a=7;b=8;d=541977;A=9*d*a^2;B=6*d*a^4;C=A*d*(a^6+32*b^6);E=ellinit([0,B,0,C,0]);P=[9*A,-12*d*A];T=[0,0];
{
my(lifted=0,pos=0,first=[],hit=[],maxdig=0);
for(n=0,60,for(j=0,1,
 my(Q=elladd(E,ellmul(E,P,n),ellmul(E,T,j)),c,U,V,f,w);
 if(#Q==1 || Q[1]==0,next);
 if(!issquare(Q[1]/A,&c),next);
 lifted++;
 if(c>=a,next);pos++;
 U=(a-c)/(2*b);V=(a+c)/(2*b);f=(1+U^6+V^6)/N;
 if(!#first&&n!=1,first=[n,j,numerator(c),denominator(c)]);
 if(ispower(f,6,&w),hit=concat(hit,[[n,j,U/w,V/w,1/w]]));
 maxdig=max(maxdig,logint(abs(numerator(c)),10)+1);
));
print([lifted,pos,maxdig,first,hit]);
}
quit
