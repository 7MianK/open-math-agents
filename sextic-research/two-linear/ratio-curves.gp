{
check(d,b,c,branch)=
my(E=ellinit([0,b*d,0,c*d^2,0]),D=ellinit([0,-2*b*d,0,(b^2-4*c)*d^2,0]),r=ellrank(E),rank=r[2],T,pts=[ [0] ],old,x,s2,ad=0);
if(rank>0,rank=min(rank,ellrank(D)[2]));
if(rank>0,return([r[1],rank,0,0]));
T=elltors(E);
for(i=1,#T[3],old=pts;pts=concat(vector(T[2][i],k,vector(#old,j,elladd(E,old[j],ellmul(E,T[3][i],k-1))))));
if(#pts!=T[1],error("torsion enumeration"));
for(i=1,#pts,if(#pts[i]==2,x=pts[i][1];if(branch==1,s2=1-x/d,if(x==-31*d,next);s2=(31*d)/(31*d+x));if(s2>0&&s2<1&&issquare(s2),ad++)));
return([r[1],rank,T[1],ad]);
}
