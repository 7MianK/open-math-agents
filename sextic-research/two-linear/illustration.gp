E=ellinit([0,48,0,279,0]);P=[3,36];print([ellrank(E),elltors(E)]);
Q=ellmul(E,P,7);if(!issquare(Q[1]/3,&s),error("missing lift"));a=numerator((1+s)/(1-s));b=denominator((1+s)/(1-s));
v=6*(a^4+b^4)+15*a*b*(a^2+b^2)+20*a^2*b^2;if(!issquare(v/6,&w),error("wrong square"));print([s,a,b,w,a%7,b%7])
