S = 2451910157011021615957946;
K = bnfinit(x^2-S, 1);
split_primes = [13,17,29,61,277,7537,6060928669];
ideal_cache = Map();
basis_list = List();

ideal_key(P) = [P.p, idealhnf(K,P)];
term_factors(t) = {
  my(factors);
  if(!mapisdefined(ideal_cache,t,&factors),
    factors=idealfactor(K,t);
    mapput(ideal_cache,t,factors)
  );
  factors
};

verify_ideal(v,P,multiplicity) = {
  my(exponents=Map());
  for(i=1,matsize(v)[1],
    my(factors=term_factors(v[i,1]));
    for(j=1,matsize(factors)[1],
      my(key=ideal_key(factors[j,1]), previous=0);
      mapisdefined(exponents,key,&previous);
      mapput(exponents,key,previous+v[i,2]*factors[j,2])
    )
  );
  if(multiplicity,
    my(key=ideal_key(P));
    mapput(exponents,key,mapget(exponents,key)-multiplicity)
  );
  my(entries=Mat(exponents));
  for(i=1,matsize(entries)[1], if(entries[i,2],error("incorrect principal ideal")))
};

include_prime(p) = {
  my(places=idealprimedec(K,p));
  if(#places!=2,error("support prime does not split"));
  for(j=1,2,
    my(P=places[j], v=bnfisprincipal(K,idealpow(K,P,4),4)[2]);
    verify_ideal(v,P,4);
    listput(basis_list,v)
  );
  print("principal fourth powers ",p)
};
for(i=1,#split_primes,include_prime(split_primes[i]));
unit_rep=bnfunits(K)[1][1];
verify_ideal(unit_rep,0,0);
place7=idealstar(K,idealprimedec(K,7)[1],2);
unit_character=ideallog(K,unit_rep,place7)[1]%3;
if(!unit_character,error("unit cube test"));
listput(basis_list,unit_rep);
cube_basis=Vec(basis_list);
print("unit certified noncube, character mod 7 = ",unit_character);
print("distinct compact factors checked ",#ideal_cache);
