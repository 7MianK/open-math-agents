\\ PARI/GP 2.17. Use gp -q -f -s 256M certify.gp.
\\ Verify each twist on its integral model, including all descent number fields.
verify(S) = {
  my(seen=Map(), c, E, R, f, key, r, t, want);
  for(j=1,#S, if(!isprime(S[j]),error("support composite")));
  for(k=0, 3^#S-1,
    c=prod(j=1,#S,S[j]^(k\3^(j-1)%3));
    E=ellinit([0,-432*c^2]);
    R=ellrankinit(E); r=ellrank(R); t=elltors(E);
    want=if(c==1,[3,[3],[[12,36]]],if(c==2,[2,[2],[[12,0]]],[1,[],[]]));
    if(r[1..2]!=[0,0] || t!=want,error("unexpected group ",[c,r,t]));
    for(j=1,#R[3],f=R[3][j];key=polredabs(f.pol);
      if(!mapisdefined(seen,key),
        if(bnfcertify(if(#f==10,f,bnfinit(f.pol,1)))!=1,error("field certification failed"));
        mapput(seen,key,1);print("certified ",key," discriminant ",f.disc)));
    print("twist ",c," rank ",r[1..2]," torsion ",t);
  );
  print("complete support ",S," with ",3^#S," twists and ",#seen," certified fields");
}
