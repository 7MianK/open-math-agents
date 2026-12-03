{
idealcheck(d,nn)=
my(B=bnfinit(x^2+d),invs=B.cyc,moduli=apply(a->gcd(6,a),invs),t=mattranspose(nn),v,classes=[],ideals,z,states=[vector(#invs)]);
for(i=1,#nn~,p=nn[i,1];e=nn[i,2]%6;if(e==0,next);
ideals=idealprimedec(B,p);if(#ideals==1&&ideals[1].f!=1,error("inert prime among norm coefficients"));
v=Vec(bnfisprincipal(B,ideals[1],0));classes=concat(classes,[[p,v]]);
states=Set(concat(vector(#states,j,vector(#ideals,k,vector(#invs,l,(states[j][l]+(2*k-3)*e*v[l])%moduli[l]))))));
print([d,invs,classes,if(setsearch(states,vector(#invs)),1,0)]);
}
