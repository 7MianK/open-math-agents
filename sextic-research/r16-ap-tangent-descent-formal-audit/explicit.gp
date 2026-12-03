h=x^3-x^2+35267*x+1305577; kk=nfinit(h); be=Mod(x,h);
A=(32*be^2-1475*be+1481851)/41; th=(175104*be^2+11211264*be+2815867431)/41;
G=[11152935456*x^3+3435631200*x^2+1499580000*x+428768800,-11742376425*x^3-3617206875*x^2-841153275*x+406144375,-2046270681*x^3-6912588075*x^2-1354876875*x-387394425,-227363409*x^3-94921875*x^2-12301875*x+16245775]; sigs=[-1,1,-1,1];a=-pollead(G[4]);S0=[2,3,5,7,13,17,37,41,61,193,409];
if(nfeltnorm(kk,A)!=1487738^2||nfeltembed(kk,A)[1]<=0||subst(-a^2*subst(G[4],x,x/a),x,th),error("number field input"));
disc=-poldisc(-a^2*subst(G[4],x,x/a));ind=sqrtint(-disc/kk.disc);if(ind^2*kk.disc!=-disc,error("order index"));rr=gcd(vector(3,i,abs(polresultant(G[i],G[4]))));if(#setminus(Set(Vec(factor(a*ind*rr)[,1])),S0),error("missing bad primes"));if(denominator(nfalgtobasis(kk,A))!=1,error("nonintegral symbol coefficient"));
probes=Set(concat(S0,Vec(factor(nfeltnorm(kk,A))[,1])));
code(w)={my(v=valuation(w,p),u=w/p^v);return(if(p==2,2*(u%8)+v%2,2*(kronecker(u,p)==-1)+v%2))};
sym(w)=prod(j=1,#pr,nfhilbert(kk,A,w,pr[j]));
{visit(chart,t,n)=
 my(fs=if(chart,apply(polrecip,G),G),w=if(chart,a-th*t,a*t-th),wp=if(chart,-th,a),d=0,r0=-1,fixed=0,allknown=1,ss=0,norm0,v,level,unst,far,sg);
 count++;depth=max(depth,n);
 for(i=1,#G,if(!bittest(active,i-1),next);v=sigs[i]*subst(fs[i],x,t);if(!v,next);
  level=vecmin(vector(3,j,valuation(subst(derivn(fs[i],j),x,t)/j!,p)+j*n));
  if(valuation(v,p)+if(p==2,3,1)<=level,if(r0>=0&&r0!=code(v),return());r0=code(v);d=-v;fixed++));
 unst=select(i->idealval(kk,wp,pr[i])+n*pr[i].e-idealval(kk,w,pr[i])<1+2*(p==2)*pr[i].e,[1..#pr]);
 far=select(i->!squares[i],unst);
 if(!#far,sg=sym(w);if(sg==expected,return()));
 if(#unst==1 && pr[unst[1]].e*pr[unst[1]].f==1 && d,
   norm0=nfeltnorm(kk,w);sg=sym(w)*nfhilbert(kk,A,d/norm0,pr[unst[1]]);if(sg==expected,return()));
 if(n>=22,error(["unresolved",p,chart,t,n]));
 for(j=0,p-1,visit(chart,t+j*p^n,n+1));
}
active=15;
{for(i=1,#probes,p=probes[i];pr=idealprimedec(kk,p);squares=apply(z->nfislocalpower(kk,z,A,2),pr);count=0;depth=0;expected=if(p==19,-1,1);if(vecmin(squares)<1,for(t=0,p-1,visit(0,t,1));visit(1,0,1),if(expected<0,error("incorrect square")));print(["place",p,squares,expected,count,depth]));}
w0=7*a-th;controlp=Set(concat(probes,Vec(factor(abs(nfeltnorm(kk,w0)))[,1])));neg=select(p->my(prs=idealprimedec(kk,p));prod(j=1,#prs,nfhilbert(kk,A,w0,prs[j]))<0,controlp);if(!setsearch(neg,19)||#neg%2,error("planted reciprocal control"));print(["rational point control at t=7",neg]);
