f=x^3+30*x^2+60*x+12;K=bnfinit(f,1);
if(bnfcertify(K)!=1||K.cyc!=[2]||K.sign!=[3,0],error("uncertified field"));
w=Mod(x,f);
gr=11551489899071508*w^2+343943789306256911*w+615647778528778658;
N=16829761372931924273;
if(nfeltnorm(K,gr)!=4*N,error("bad norm"));
a=w^2/12+5*w/2+5;b=-w^2/6-5*w-9;
if(K.fu[1]!=12*a^3||K.fu[2]!=3*b^3,error("bad unit identifications"));
bigs=[(-147*w^2-4128*w-922)/2,(-161*w^2-4522*w-1010)/2,(-307*w^2-8632*w-1928)/2];
Zm=matrix(3,3,i,j,nfalgtobasis(K,bigs[j])[i]);if(abs(matdet(Zm))!=1,error("not integral basis"));
cc=[93380822,1210643,-7244294,806374,-35282535,3527996,-3936841,-2609588,1160346,-941151];
{my(ii=0);for(i=0,3,for(j=0,3-i,my(k=3-i-j);ii++;if(6/(i!*j!*k!)*nfelttrace(K,gr*bigs[1]^i*bigs[2]^j*bigs[3]^k/Mod(deriv(f),f))!=3*cc[ii],error("wrong cubic coefficient"))));}
pol=sum(i=0,3,sum(j=0,3-i,cc[(9-i)*i/2+j+1]*x^i*y^j));
EE=ellminimalmodel(ellinit(ellfromeqn(pol)));EQ=ellminimalmodel(ellinit([0,0,0,0,-3391*N^2]));
if(EE[1..5]!=EQ[1..5],error("wrong Jacobian"));
print("field, two unit identities, reduced ternary cubic coefficients and Jacobian verified");
