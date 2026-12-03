#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <tuple>
#include <vector>

using U=std::uint64_t;
using Wide=__uint128_t;
Wide sixth(U x){Wide y=Wide(x)*x;return y*y*y;}
bool prime(int x){if(x<2)return false;for(int i=2;i*i<=x;++i)if(x%i==0)return false;return true;}
struct Table{
    int m;std::vector<char> admit;
    Table(int p,int q):m(q),admit(q*q){
        std::vector<int> squares(q),sixths(q);
        std::set<int>S,Sp;
        for(int i=0;i<q;++i){
            int x=i*i%q;squares[i]=x;sixths[i]=x*x%q*x%q;S.insert(x);Sp.insert(x%p);
        }
        std::vector<char> cubic(q*q);
        for(int x:S)for(int y:S)for(int z:S){
            int n=(x+y+z)%q;
            int t=((x*x%q*x)+(y*y%q*y)+(z*z%q*z))%q;
            cubic[n*q+t]=1;
        }
        for(int c=0;c<q;++c)for(int f=0;f<q;++f){
            int n=(squares[f]+squares[c])%q,t=(sixths[f]+2*q-2*sixths[c])%q;
            admit[c*q+f]=(p%4==1 && Sp.count(n%p)) || cubic[n*q+t];
        }
    }
};
int main(int argc,char**argv){
    int h=argc>1?std::stoi(argv[1]):100000;
    if(h<1 || h>1000000)return 1;
    std::vector<std::pair<int,int>> mods={{19,19},{31,31},{43,43},{7,343},{3,243},{2,256},{11,121},{13,169},{19,361},{5,125},{17,289}};
    std::set<int> init={7,19,31,43,11,13,5,17};
    for(int p=5;p<255;p++)if(prime(p) && !init.count(p))mods.emplace_back(p,p);
    std::vector<Table> tests;
    for(auto [p,q]:mods)tests.emplace_back(p,q);
    U primitive=0,real=0,passed=0;
    for(int c=84;c<h;c+=84){
        std::vector<const char*> rows;
        for(auto &test:tests)rows.push_back(test.admit.data()+(c%test.m)*test.m);
        for(int f=c+1;f<=h;f++){
            if(std::gcd(f,c)>1)continue;
            ++primitive;
            Wide cf=sixth(c),ff=sixth(f),n=U(f)*f+U(c)*c;
            if(ff<2*cf || 9*(ff-2*cf)<n*n*n)continue;
            ++real;bool ok=true;
            for(unsigned j=0;j<tests.size();j++)if(!rows[j][f%tests[j].m]){ok=false;break;}
            if(ok){++passed;std::cout<<f<<" "<<c<<"\n";}
        }
    }
    std::cerr<<"height "<<h<<" primitive "<<primitive<<" real "<<real<<" finite "<<passed<<"\n";
}
