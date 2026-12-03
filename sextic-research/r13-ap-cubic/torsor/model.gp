default(realprecision,100);
f=x^3+30*x^2+60*x+12;K=bnfinit(f,1);
gammarep=Mod(11551489899071508*x^2+343943789306256911*x+615647778528778658,f);
cr=gammarep/Mod(deriv(f),f);
es=nfeltembed(K,cr);
em=matrix(3,3,i,j,abs(es[i])^(1/3)*nfeltembed(K,K.zk[j])[i]);H=qflll(em);bs=vector(3,j,nfbasistoalg(K,H[,j]));
tt=varhigher("T0",x);ss=varhigher("S0",tt);rr=varhigher("R0",ss);
{my(coeff=List());for(i=0,3,for(j=0,3-i,k=3-i-j;aa=6/(i!*j!*k!)*nfelttrace(K,cr*bs[1]^i*bs[2]^j*bs[3]^k);listput(coeff,[i,j,k,aa])));print(["coeff",Vec(coeff)]);}
print(["basis",H[,1]~,H[,2]~,H[,3]~]);
cell(i,j)={my(u=K.fu[1]^i*K.fu[2]^j,done=0);for(a=0,2,for(b=0,2,my(w=nfroots(K,tt^3-u/(2^a*3^b)));if(#w,print(["units",i,j,a,b,Vec(lift(w[1]))]);done++)));if(done!=1,error("bad unit identification"));};
cell(1,0);cell(0,1);
