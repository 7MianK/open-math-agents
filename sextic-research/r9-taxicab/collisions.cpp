// Enumerate all proper equal-sum-of-two-cubes collisions with both bases <= H.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <queue>
#include <vector>
struct Pair { std::uint64_t n; int a,b; };
struct BySum { bool operator()(Pair l,Pair r) const { return l.n>r.n; } };
int main(int argc,char**argv){
  assert(argc==2);int h=std::atoi(argv[1]);assert(0<h&&h<=100000);
  std::vector<std::uint64_t> cube(h+1);
  std::priority_queue<Pair,std::vector<Pair>,BySum> todo;
  for(int a=1;a<=h;++a){cube[a]=std::uint64_t(a)*a*a;todo.push({2*cube[a],a,a});}
  std::vector<Pair> previous;std::uint64_t target=0,seen=0,primitive=0;
  while(!todo.empty()){
    Pair t=todo.top();todo.pop();++seen;
    if(t.n!=target){previous.clear();target=t.n;}
    for(auto s:previous){
      if(std::gcd(std::gcd(s.a,s.b),std::gcd(t.a,t.b))!=1)continue;
      auto l=s,r=t;
      if(l.b>r.b)std::swap(l,r);
      std::cout<<l.a<<' '<<l.b<<' '<<r.a<<' '<<r.b<<' '<<r.n<<'\n';++primitive;
    }
    previous.push_back(t);
    if(t.b<h)todo.push({cube[t.a]+cube[t.b+1],t.a,t.b+1});
  }
  assert(seen==std::uint64_t(h)*(h+1)/2);
  std::cerr<<h<<' '<<seen<<' '<<primitive<<'\n';
}
