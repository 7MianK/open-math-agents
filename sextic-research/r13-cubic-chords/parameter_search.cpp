#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
struct Prime {
  unsigned p;
  std::vector<unsigned> slopes;
  std::vector<unsigned char> good;
  bool allows(unsigned a,unsigned b)const {return good[(b%p)*p+a%p];}
};
int main(int argc,char** argv){
  if(argc!=3)return 2;
  unsigned bound=std::stoul(argv[2]);std::ifstream file(argv[1]);std::vector<Prime> tests;
  unsigned p,k;
  while(file>>p>>k){
    Prime t{p,{},std::vector<unsigned char>(p*p)};
    for(unsigned i=0;i<p;i++)t.good[i]=1;
    for(unsigned j=0;j<k;j++){
      unsigned r;file>>r;t.slopes.push_back(r);
      for(unsigned b=1;b<p;b++)t.good[b*p+(b*r)%p]=1;
    }
    tests.push_back(std::move(t));
  }
  if(tests.empty())throw std::runtime_error("empty table");
  auto& first=tests[0];std::uint64_t attempts=0,passed=0;
  for(unsigned b=1;b<=bound;b++){
    unsigned end=(3*b)/4,p=first.p;
    auto run=[&](unsigned a){
      ++attempts;
      for(size_t i=1;i<tests.size();i++)if(!tests[i].allows(a,b))return;
      if(std::gcd(a,b)==1){++passed;std::cout<<a<<" "<<b<<"\n";}
    };
    if(b%p==0){for(unsigned a=1;a<=end;a++)run(a);continue;}
    for(auto r:first.slopes){
      unsigned a=(b%p)*r%p;if(!a)a=p;
      for(;a<=end;a+=p)run(a);
    }
  }
  std::cerr<<"B "<<bound<<" primes "<<tests.size()<<" first-prime survivors "<<attempts<<" reduced modular survivors "<<passed<<"\n";
}
