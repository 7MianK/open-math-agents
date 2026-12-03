read("legendre.gp");
v=-12/th;if(!polisirreducible(f),error("irreducibility failure"));
P=idealprimedec(K,3391);for(i=1,#P,print(["j at 3391",P[i].e,idealval(K,F.j,P[i])]));
ctrl(gam,h,d,z)={my(n=nfeltnorm(K,h),G0=nfeltnorm(K,gam)/gam,C0=2*G0,w=gam*h^6,ww=lift(w),M0=polcoef(ww,0),B0=-polcoef(ww,1),r0=M0/B0,x0=C0*r0,y0=C0*2*G0*d/z*(n/h)^3/B0);if(polcoef(ww,2)!=0||r0!=2*(d/z)^2||y0^2!=x0*(x0^2-C0*uu*x0+C0^2*vv),error("bad legendre map"));print(["verified reconstruction",d,z,Vec(lift(h))]);};
g0=2-4*th;ctrl(g0,1,1,2);h=th+3;ctrl(g0/h^6,h,1,2);
