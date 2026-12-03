f=x^3-x^2-2716798806*x-54668111641344;K=bnfinit(f,1);ps=[2,3,5,17,22713910537];C=3^2*5^2*17^2*22713910537;
if(#K.cyc,error("compute explicit other ideal representatives"));G=List();PP=List();meta=List();
{for(i=1,#ps,p=ps[i];dec=idealprimedec(K,p);for(j=1,#dec,pr=dec[j];gg=bnfisprincipal(K,pr,4)[2];listput(PP,pr);listput(G,gg);listput(meta,[p,pr.e,pr.f,if(pr.f==1,lift(nfmodpr(K,x,pr)),-1)])));};
listput(G,bnfunits(K)[1][1]);G=Vec(G);PP=Vec(PP);print(["meta",Vec(meta)]);
{p=3; ii=select(j->PP[j].p==3,[1..#PP]); bd=vector(#ii,j,idealstar(K,idealpow(K,PP[ii[j]],2),1,3));
for(j=1,#ii,my(k=ii[j]); print(["G", j, Vec(ideallog(K,2,bd[j])),vector(#G,g,Vec(ideallog(K,if(g==k,matconcat([G[g],Mat([p,-1])]~),G[g]),bd[j])))]));
C=3^2*5^2*17^2*22713910537;
D=7;dep=3^D;set=List();
for(ch=1,2,for(t=0,if(ch==1,dep-1,dep/p-1), my(xi=if(ch==1,t,1),b=if(ch==1,1,p*t),al=xi-b*x, elt=vector(2),n=nfeltnorm(K,al),v=valuation(n,3));
if(v<D-1 && ( (v-2)%3 || !setsearch([1,8],lift(Mod((n/3^v)/(C/9),9)))),next);
for(j=1,2,my(vw=idealval(K,al,PP[ii[j]]));elt[j]=if(vw>=D-1,[-1,[]],[vw%3,Vec(ideallog(K,al/3^vw,bd[j]))]));listput(set,elt)));
print(["source",Set(Vec(set))]);}
