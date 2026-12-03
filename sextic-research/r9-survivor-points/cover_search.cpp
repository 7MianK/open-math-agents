#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using I=long long;
using Wide=__int128_t;
Wide cube(I x) {return Wide(x)*x*x;}
bool exact_cube(Wide v,I &ans) {
    bool neg=v<0;if(neg)v=-v;
    ans=std::llround(std::cbrt(static_cast<long double>(v)));
    while(cube(ans)<v)++ans;
    while(cube(ans)>v)--ans;
    bool ok=cube(ans)==v;
    if(neg)ans=-ans;
    return ok;
}
int main(int argc,char**argv) {
    if(argc!=2)return 1;
    const I h=std::atoll(argv[1]);
    if(h<1 || h>5000000)return 1;
    I d,A,B,C,count;
    while(std::cin>>d>>A>>B>>C>>count) {
        if(d<=0 || d>100000000000000000LL || C<2 || count<1)return 2;
        std::vector<I> roots(count), current(count);
        for(auto &r:roots) {std::cin>>r;if(r<=0||r>=C)return 2;}
        I candidates=0,hits=0;
        for(I j=1;j<=h;++j) {
            for(I ix=0;ix<count;++ix) {
                I &res=current[ix];
                res+=roots[ix];if(res>=C)res-=C;
                for(I i=(res+h)%C-h;i<=h;i+=C) {
                    if(!i || std::gcd(i,j)!=1)continue;
                    Wide n=Wide(A)*cube(i)+Wide(B)*cube(j);
                    if(n==0 || n%C!=0)continue;
                    ++candidates;
                    I k;
                    if(exact_cube(n/C,k)) {
                        ++hits;
                        std::cout<<"H "<<d<<" "<<A<<" "<<B<<" "<<C<<" "<<i<<" "<<j<<" "<<k<<"\n";
                    }
                }
            }
        }
        std::cout<<"S "<<d<<" "<<A<<" "<<B<<" "<<C<<" "<<h<<" "<<candidates<<" "<<hits<<std::endl;
    }
}
