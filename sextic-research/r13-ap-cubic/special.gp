f=x^3+30*x^2+60*x+12; K=nfinit(f);
N=16829761372931924273;
gr=11551489899071508*x^2+343943789306256911*x+615647778528778658;
if(nfeltnorm(K,gr)!=4*N||nfeltsign(K,gr)!=[1,1,1]||nfeltsign(K,x)!=[-1,-1,-1],error("norm or real place"));
if(N!=740945129*22713910537,error("support factorization"));
{forprime(p=2,3,my(P=idealprimedec(K,p)[1],v=(2-x)/Mod(gr,f),bid=idealstar(K,idealhnf(K,p^4),1,6));
if(P.e!=3||idealval(K,v,P)!=0||ideallog(K,v,bid)!=vector(#bid.cyc,i,0)~,error("wild unit check")));}
{my(p=3391,D=idealprimedec(K,p),v=(32-x)/Mod(gr,f));
for(i=1,#D,if(idealval(K,v,D[i])!=0||nfmodpr(K,v,D[i])^((p^D[i].f-1)/gcd(6,p^D[i].f-1))!=1,error("ramified field unit check")));}
cases=[[17,2,1,0],[19,3,1,0],[43,2,1,0],[313,27,100,0],[740945129,187871967,1,1],[22713910537,7210741453,49,1]];
{for(j=1,#cases,my(p=cases[j][1],r=cases[j][2],h=cases[j][3],ex=cases[j][4],D=idealprimedec(K,p),a=2*r^2-x,count=0);
if(!isprime(p)||4*r%p==0||valuation(N,p)!=ex,error("branch input"));
for(i=1,#D,my(P=D[i],aa=nfmodpr(K,a,P),v=idealval(K,gr,P));if(aa==0,
  if(P.e!=1||P.f!=1||v!=ex,error("bad matched factor"));count++,
  if(v!=0|| (aa/nfmodpr(K,gr*h^2,P))^((p^P.f-1)/gcd(6,p^P.f-1))!=1,error("bad companion unit"))));
if(count!=1,error("expected one matched factor")));}
print("real, two wild, one ramified field unit and six simple-branch places passed");
