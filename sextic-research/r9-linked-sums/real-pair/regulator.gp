S = 2451910157011021615957946;
disc = 4*S;
sd = sqrtint(disc);
bits = 48;
one = 2^bits;
K = 1024;
table = vector(K+1,j,sqrtnint(2^(bits*K+j-1),K));
for(j=0,K,if(table[j+1]^K>2^(bits*K+j) || (table[j+1]+1)^K<=2^(bits*K+j),error("power table")));
table2 = 2*table;
if(2*sum(j=0,9,1/((2*j+1)*3^(2*j+1)))<=693147/10^6,error("log 2 lower bound"));

unsigned_key(F,root) = {
  my(v=Vec(F));
  if(abs(v[1])>root || v[2]<0 || v[2]>root,error("invalid reduced form"));
  abs(v[1])+(root+1)*v[2]
};

control(d,expected_sign,unit) = {
  my(D=4*d, root=sqrtint(D), F=qfbred(Qfb(1,0,-d)), start=unsigned_key(F,root));
  my(sq=Mod(2*x,x^2-d), ratio=1, b);
  for(i=1,20,
    b=Vec(F)[2];
    ratio *= (sq+b)/(sq-b);
    F=qfbred(F,1,root);
    if(unsigned_key(F,root)==start,
      if(sign(Vec(F)[1])!=expected_sign || ratio!=Mod(unit,x^2-d)^2,error("control failed"));
      print("ordinary regulator control d=",d," signed return ",expected_sign," steps ",i);
      return()
    )
  );
  error("control did not return")
};
control(2,-1,1+x);
control(3,1,2+x);

step_bounds(b) = {
  my(den=disc-b^2, u=max(one,(one*(sd+b)^2)\den), v=(one*(sd+1+b)^2+den-1)\den);
  my(eu=logint(u,2)-bits, ev=logint(v,2)-bits, mu=u>>eu, mv=(v+(1<<ev)-1)>>ev);
  my(lo=max(0,setsearch(table2,2*mu-1,1)-2), hi=setsearch(table2,2*mv-1,1)-1);
  if(lo>K || hi>K,error("distance bound index"));
  [K*eu+lo,K*ev+hi]
};

F = qfbred(Qfb(1,0,-S));
seen = Map();
total_bounds = [0,0];
seed_index = 180000;
baby_steps = 450000;
max_shift = 300;

babies() = {
  for(i=0,baby_steps,
    my(id=unsigned_key(F,sd));
    if(mapisdefined(seen,id),error("early unit"));
    mapput(seen,id,1);
    if(i==seed_index, G=F; seed_bounds=total_bounds);
    if(i<baby_steps, total_bounds+=step_bounds(Vec(F)[2]); F=qfbred(F,1,sd))
  );
  print("baby ",baby_steps," ",total_bounds," seed ",seed_index," ",seed_bounds);
  if(seed_bounds[1]<=max_shift*K || seed_bounds[2]+max_shift*K>=total_bounds[1],
    error("giant spacing does not cover the circle")
  )
};
babies();

H = F;
target = 120600000000;
giants() = {
  for(j=1,1000000,
    my(raw=qfbcompraw(G,H), v=Vec(raw), reduced=qfbredsl2(raw,sd), M=reduced[2]);
    my(r=M[2,1], t=2*v[1]*M[1,1]+v[2]*r, den=abs(t^2-disc*r^2));
    if(!den || (abs(t)+(sd+1)*abs(r))^2>2^max_shift*den,error("giant reduction shift"));
    H=reduced[1];
    my(id=unsigned_key(H,sd));
    if(mapisdefined(seen,id),error("unexpected principal-cycle return"));
    my(distance=total_bounds[1]+j*(seed_bounds[1]-max_shift*K)-total_bounds[2]);
    my(lower=(distance*693147)\(2*K*10^6));
    if(lower>target,print("no recurrence, giant steps ",j," regulator > ",lower);return());
    if(j%100000==0,print("giants ",j," lower ",lower))
  );
  error("target was not attained")
};
giants();
