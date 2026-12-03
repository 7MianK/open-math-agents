f=x^3+30*x^2+60*x+12;K=nfinit(f);th=Mod(x,f);
N=16829761372931924273;D=10173;elt=11551489899071508*th^2+343943789306256911*th+615647778528778658;c=elt/Mod(deriv(f),f); b=3391^2*N*c^3;
if(nfeltnorm(K,c)!=-4*N/poldisc(f)||-4*D^3*nfeltnorm(K,c)!=3391^2*N,error("bad coefficient"));
E=ellinit([0,b],K);q=ellglobalred(E);print(["conductor",factor(idealnorm(K,q[1])),"Tamagawa",q[3]]);
show=vector(matsize(q[4])[1],i,[q[4][i,1].p,q[4][i,1].e,q[4][i,1].f,q[4][i,2],q[5][i][2],q[5][i][4]]);print(["local",show]);
