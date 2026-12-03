A=73049655516952833754622306;B=-724258581982766946131745; D=10173; q=-740945129; N=16829761372931924273;
f=x^3-x^2-2716798806*x-54668111641344;K=nfinit(f);e=Mod(x,f);
if(!isprime(-q)||!isprime(22713910537)||A^2-D*B^2!=q^3||K.disc!=-3391*q^2||K.index!=510,error("dual arithmetic"));
if(kronecker(-3391,-q)!=-1||qfbclassno(-3391)!=37,error("quadratic class number or splitting"));
t=(-62*e^2+2016407*e+112293678533)/17; s=2016345+62*e;
if(t^3-3*q*t-2*A!=0||s*t!=34388566541*e+957563299546797,error("coordinates"));
cc=3*N*B^2*nfeltnorm(K,s); C=3^2*5^2*17^2*22713910537;
if(!ispower(cc/C,3),error("wrong cubefree target"));
print("dual field, norm class, transformed coordinates, class-number inputs and target verified");
