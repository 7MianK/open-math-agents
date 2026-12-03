read("curve.gp");
EE=ellinit([0,-27*b],K);Q=ellglobalred(EE);print(["dual tamagawa",Q[3],"sign",nfeltsign(K,b)]);p=idealprimedec(K,3)[1];A=elllocalred(E,p);B=elllocalred(EE,p);d=idealval(K,B[3][1]/A[3][1],p);print(["local differential valuation",d,p.f,"isogeny ratio",Q[3]/q[3]*3^(p.f*d)/9]);
