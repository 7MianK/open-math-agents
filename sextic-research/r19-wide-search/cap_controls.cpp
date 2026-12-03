#define main census_entry
#include "search.cpp"
#undef main
#include <random>
int main(){
    PairTable capped(2048,1),standard(2048,16);
    if(capped.bloom.size()*8!=1048576||standard.bloom.size()<=capped.bloom.size())return 2;
    std::mt19937 rng(8620431);unsigned searches=0;
    for(unsigned k=2;k<=4;k++)for(unsigned j=0;j<300;j++){
        U s=0;for(unsigned t=0;t<k;t++)s+=sixth(1+rng()%2048);
        for(int change=-1;change<=1;change++){
            const auto a=capped.represent(k,s+change),b=standard.represent(k,s+change);
            if(a!=b||(!change&&!a))throw std::runtime_error("Bloom cap disagreement");
            if(a){U sum=0;for(auto x:*a)sum+=sixth(x);if(sum!=s+change)throw std::runtime_error("false positive");}searches++;
        }
    }
    std::cout<<searches<<" exact 2/3/4-term and neighboring searches match across caps, including 900 planted positives.\n";
}
