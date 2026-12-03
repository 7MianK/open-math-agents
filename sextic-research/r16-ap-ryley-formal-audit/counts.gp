F=x^5+45*x^4+675*x^3+3888*x^2+8748*x+6561;
forprime(p=5,1500,my(h=hyperellcharpoly(F*Mod(1,p)),m=subst(h,x,1));if(m%19==0||p<40,print([p,m,factorint(m)])));
