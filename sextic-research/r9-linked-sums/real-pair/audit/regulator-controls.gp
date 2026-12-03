\\ Numerical controls on small real quadratic fields. Run with PARI/GP 2.17.2.
\\ Independent of the large field and of its regulator certificate run.
default(realprecision,78);
tol=10^-52;
bits=48; one=2^bits; K=1024;
tab=vector(K+1,j,sqrtnint(2^(bits*K+j-1),K)); db=2*tab;
key(F)=[abs(component(F,1)),component(F,2)];
bounds(b,disc,sd)={my(den=disc-b^2,u=max(one,(one*(sd+b)^2)\den),v=(one*(sd+1+b)^2+den-1)\den,eu=logint(u,2)-bits,ev=logint(v,2)-bits,mu=u>>eu,mv=(v+(1<<ev)-1)>>ev,lo=max(0,setsearch(db,2*mu-1,1)-2),hi=setsearch(db,2*mv-1,1)-1);[K*eu+lo,K*ev+hi]};
nplus=0;nminus=0;steps=0;comps=0;shifts=0;gcds=0;maxlen=0;
audit(m)={
  my(disc=4*m,sd=sqrtint(disc),s=sqrt(disc),F0=qfbred(Qfb(1,0,-m)),F=F0,
     R=quadregulator(disc),epsilonNorm=quadunitnorm(disc),rad=quadgen(disc),exactProduct=1,found=Map(),states=List(),
     dist=0.,qb=0.,L=0,vv,h,CF=1,delta,T,gcd0,k,eq,g,hf,aa,bb,pp,qq,gg,pbasis,abasis,raw,reduced,rm,M,t,r,
     correction,e,stored,pre,boundsLR,dx,quot,period);
  if(qfbred([Qfb(1,0,-m),0.])!=[F0,0.],error("initial point ",m));
  while(!mapisdefined(found,key(F)),
    vv=Vec(F); mapput(found,key(F),dist); listput(states,[F,dist]);
    boundsLR=bounds(vv[2],disc,sd);
    dx=log((s+vv[2])/(s-vv[2]))/2;
    if(!(boundsLR[1]<=dx*2*K/log(2)+tol && dx*2*K/log(2)<=boundsLR[2]+tol),error("interval ",m));
    quot=(s+vv[2])/(2*abs(vv[3])); qb+=log(quot);
    exactProduct *= (rad+vv[2]/2)/abs(vv[3]);
    T=qfbred([F,dist],1); if(abs(T[2]-dist-dx)>tol,error("neighbor ",m));
    if(qfbred(F,1,sd)!=T[1],error("neighbor form ",m));
    F=T[1];dist+=dx;L++;
  );
  if(key(F)!=key(F0) || abs(R-dist)>tol || abs(qb-R)>tol,error("period ",m));
  if(exactProduct!=quadunit(disc),error("exact fundamental unit ",m));
  if((-1)^L!=epsilonNorm || component(F,1)!=epsilonNorm*component(F0,1),error("norm parity ",m));
  if(epsilonNorm==1,nplus++,nminus++);
  maxlen=max(maxlen,L);steps+=L;
  for (trial=1,4,
    g=states[1+(trial*L\5)%L]; hf=states[1+((trial+2)*L\7)%L];
    raw=qfbcompraw(g,hf); pre=g[2]+hf[2];
    if(abs(raw[2]-pre)>tol,error("raw distance ",m));
    aa=component(g[1],1); bb=component(hf[1],1); pp=component(g[1],2)/2; qq=component(hf[1],2)/2;
    gg=gcd([aa,bb,pp+qq]); if(gg>1,gcds++);
    pbasis=mathnf([aa*bb,aa*qq,bb*pp,pp*qq+m;0,aa,bb,pp+qq]);
    abasis=mathnf(gg*[component(raw[1],1),component(raw[1],2)/2;0,1]);
    if(pbasis!=abasis,error("raw quadratic ideal lattice ",m));
    rm=qfbredsl2(raw[1],sd); M=rm[2]; r=M[2,1]; t=2*component(raw[1],1)*M[1,1]+component(raw[1],2)*r;
    correction=log(abs((t+s*r)/(t-s*r)))/2;
    if(abs(correction)>tol,shifts++);
    reduced=qfbred(raw);
    if(reduced[1]!=rm[1] || abs(reduced[2]-pre-correction)>tol,error("signed offset ",m," ",trial));
    if(!mapisdefined(found,key(rm[1]),&stored),error("reduced key absent ",m));
    e=pre+correction-stored; if(abs(e-round(e/R)*R)>tol,error("residue distance ",m));
    comps++
  );
};
forstep(m=2,5000,4,if(issquarefree(m),audit(m)));
print("fundamental-unit norms +1/-1: ",[nplus,nminus],"; complete ordinary cycle steps ",steps,"; largest period ",maxlen);
print("raw products / nonzero signed reduction corrections / nontrivial composition gcd: ",[comps,shifts,gcds]);
if(min(nplus,nminus)<=0 || shifts==0 || gcds==0,error("weak sample"));
