one(f,c)={my(n=f^2+c^2,k=c^2*(f^4+f^2*c^2+c^4),E=ellinit([0,4*n^2,0,16*n*k,16*k^2]),T=elltors(E),z=ellrank(E,0));print([f,c,z[1],z[2],T[1],T[2],z[4]]);};
forstep(c=42,84,42,for(f=c+1,c+31,if(gcd(f,c)==1,one(f,c))));
