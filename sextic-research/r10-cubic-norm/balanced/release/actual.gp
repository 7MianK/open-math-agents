{my(b=given[1],c=given[2],a=-b-c,base,forms,pair,vs,qr);

 if(b%2==0,t=a;
a=b;
b=t,if(c%2==0,t=a;
a=c;
c=t));

 forms=[((b-c)^2-x*a^2)/4,(c-a)^2-x*b^2,(a-b)^2-x*c^2];

 if(lift(Mod(prod(i=1,3,forms[i])-rel/(42^6),f))!=0,error("control product failed"));

 for(i=1,3,vs=vector(#PP,j,idealval(K,forms[i],PP[j])%3);

 forprime(q=5,100,if(gcd(C*6*K.disc,q)!=1,next);

 qr=idealprimedec(K,q);
for(j=1,#qr,if((q^qr[j].f-1)%3!=0||nfmodpr(K,forms[i],qr[j])==0,next);

 my(bid=idealstar(K,idealhnf(K,qr[j]),1,3),ee=vector(#gs,z,ideallog(K,gs[z],bid)[1]%3),u=ee[#gs]);

 if(u%3,qq=((ideallog(K,forms[i],bid)[1]-sum(z=1,#PP,vs[z]*ee[z]))/Mod(u,3));
print(["true",i,concat(vs,[lift(qq)])]);
break(2)))));
}
