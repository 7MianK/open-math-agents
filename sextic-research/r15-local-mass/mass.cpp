// Sixth powers partition nonzero residues into at most six multiplicative cosets.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using Wide=unsigned __int128;
std::string decimal(Wide a){
    if(!a)return "0";
    std::string s;
    while(a){s.push_back('0'+a%10);a/=10;}
    std::reverse(s.begin(),s.end());return s;
}
unsigned sixth(unsigned x,unsigned p){
    uint64_t a=uint64_t(x)*x%p*x%p;
    return a*a%p;
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    unsigned high=std::stoul(argv[1]);
    if(high>1000000)return 2;
    std::vector<bool> prime(high+1,true);
    for(unsigned p=2;p*p<=high;p++)if(prime[p])
        for(unsigned n=p*p;n<=high;n+=p)prime[n]=false;
    for(unsigned p=5;p<=high;p++)if(prime[p]){
        unsigned g=std::gcd(6U,p-1);
        std::vector<unsigned> subgroup;
        std::vector<bool> seen(p);
        for(unsigned x=1;x<p;x++){
            auto h=sixth(x,p);
            if(!seen[h]){subgroup.push_back(h);seen[h]=true;}
        }
        std::vector<unsigned> representative{0},cls(p);
        for(unsigned x=1;x<p;x++)if(!cls[x]){
            auto c=representative.size();
            representative.push_back(x);
            for(auto h:subgroup)cls[uint64_t(x)*h%p]=c;
        }
        if(representative.size()!=g+1||representative[1]!=1)return 1;
        std::array<std::array<unsigned,7>,7> add{};
        for(unsigned i=0;i<=g;i++){
            auto r=representative[i];
            add[i][i]=1;
            for(auto h:subgroup)add[i][cls[(r+p-h)%p]]+=g;
        }
        std::array<Wide,7> previous{1};
        for(unsigned step=0;step<5;step++){
            std::array<Wide,7> next{};
            for(unsigned i=0;i<=g;i++)
                for(unsigned j=0;j<=g;j++)next[i]+=Wide(add[i][j])*previous[j];
            previous=next;
        }
        Wide total=previous[0];
        for(unsigned i=1;i<=g;i++)total+=previous[i]*subgroup.size();
        Wide expected=1;for(int k=0;k<5;k++)expected*=p;
        if(total!=expected)throw std::runtime_error("count mismatch");
        std::cout<<p<<" "<<decimal(previous[1])<<" "<<decimal(previous[0]-1)<<"\n";
    }
}
