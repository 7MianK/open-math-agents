f=x^3+30*x^2+60*x+12;bn=bnfinit(f,1);th=Mod(x,f);aa=-121*th^2-3438*th-767;
z=varhigher("z",x);L=rnfisnorminit(bn,z^2-aa,1);g=rnfisnorm(L,2*th);if(g[2]!=1,error("no norm found"));w=lift(g[1]);s=Mod(polcoef(w,0,z),f);tt=Mod(polcoef(w,1,z),f);
if(s^2-aa*tt^2!=2*th,error("bad norm"));print(["success",Vec(lift(s)),Vec(lift(tt))]);
read("../r15-ap109-audit/tangent-data.gp");
nn=740945129*22713910537;
rho=(2*th*V-s*U)/(2*(U-s*V));if(poldegree(lift(rho))==0,error("rational root"));
G=((1-rho)^6+1+(1+rho)^6)/nn;q=lift(G/aa);dr=denominator(lift(rho));dq=denominator(q);
print([dr,dq,type(dr),type(dq),type(rho),type(q),variable(q),rho==0]);print(Str(rho)[1..100]);
