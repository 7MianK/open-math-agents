"""Check the exact 3-isogenous model using the binary cubic Hessian and Jacobian derivative."""
import sympy as s
T,S=s.symbols('T S'); a,b,c,d=1,735,36015,8506257
F=a*T**3+b*T*T*S+c*T*S*S+d*S**3
Delta=s.discriminant(F.subs(S,1),T)
H=(b*b-3*a*c)*T*T+(b*c-9*a*d)*T*S+(c*c-3*b*d)*S*S
G=F.diff(T)*H.diff(S)-F.diff(S)*H.diff(T)
assert s.expand(G**2-4*H**3+27*Delta*F**2)==0
N=4290108527655447713747049;K=32*N
B=16*Delta*K*K//16**6
assert 16*Delta*K*K==16**6*B
assert B==-27*58771*6706181*N*N
p=75265061888692065153457;assert s.isprime(p) and B%p**2==0 and B%p**3
print('disc F =',Delta,'H =',H,'G =',G)
print('isogenous target coefficient =',-27*B,'Jacobian coefficient =',B)
