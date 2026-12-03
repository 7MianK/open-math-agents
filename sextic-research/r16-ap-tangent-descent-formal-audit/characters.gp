read("../r16-ap-tangent-descent/release/init.gp");
plist=[2,3,7,17,19,193];
mkbase(pr)={my(p=pr.p,dim=if(p==2,2+pr.e*pr.f,2),basis=List(),rep=[1],v);for(k=1,4000,if(k==1,v=nfbasistoalg(K,pr[2]),my(k0=k-2);v=nfbasistoalg(K,[k0%13-6,(k0\13)%11-5,(k0\143)%7-3]~));if(!v,next);if(#select(w->nfislocalpower(K,pr,v/w,2),rep)==0,listput(basis,v);rep=concat(rep,apply(w->w*v,rep)));if(#basis==dim,return(Vec(basis))));error("could not generate local probes")};
enc(j,w)=sum(k=1,#probe[j],(nfhilbert(K,w,probe[j][k],pr[j])<0)*2^(k-1));
tag(w)=sum(j=1,#pr,enc(j,w)*off[j]);
qcode(m)={my(v=valuation(m,p),u=m/p^v);return(if(p==2,2*(u%8)+v%2,2*(kronecker(u,p)==-1)+v%2))};
Nct=0; mx=0;
{dfs(chart,t,n)=
 my(vs=if(chart,apply(s->subst(polrecip(s),x,t),G),apply(s->subst(s,x,t),G)),fs=if(chart,apply(polrecip,G),G),fixed=0,A=0,code=-1,center=1,c0=-1,mm,prec,w,wp,Nw,good,unst,fac,ans);
 Nct++;mx=max(mx,n);
 for(i=1,4,mm=sg[i]*vs[i];if(!mm,center=0;next);
    if(c0!=-1 && c0!=qcode(mm),center=0);c0=qcode(mm);
    prec=vecmin(vector(3,j,valuation(subst(derivn(fs[i],j),x,t)/j!,p)+j*n));
    if(prec-valuation(mm,p)>=if(p==2,3,1),if(code!=-1&&code!=qcode(mm),return());code=qcode(mm);A=-mm;fixed++));
 w=if(chart,a-th*t,a*t-th);wp=if(chart,-th,a);Nw=nfeltnorm(K,w);
 good=vector(#pr,j,idealval(K,wp,pr[j])+n*pr[j].e-idealval(K,w,pr[j])>=1+2*(p==2)*pr[j].e);
 unst=select(j->!good[j],[1..#pr]);
 if(!#unst && (center||fixed==4||mapisdefined(out,tag(w*Nw))||n>=18),mapput(out,tag(w*Nw),1);return());
 if(#unst==1 && pr[unst[1]].e*pr[unst[1]].f==1 && A && fixed>=3,
    ans=sum(j=1,#pr,enc(j,if(j==unst[1],w*Nw,w*A))*off[j]);mapput(out,ans,1);return());
 if(n>18,error(["unresolved disk",p,chart,t,n]));
 for(i=0,p-1,dfs(chart,t+i*p^n,n+1));
}
{for(ip=1,#plist,p=plist[ip];pr=idealprimedec(K,p);probe=apply(mkbase,pr);off=vector(#pr,i,2^sum(j=1,i-1,#probe[j]));out=Map();Nct=0;mx=0;
 for(t=0,p-1,dfs(0,t,1));dfs(1,0,1);
 print([p,apply(tag,ug),Vec(out),Nct,mx]);)}
