#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using i128=__int128_t;
using coefs=std::array<long long,10>;
static i128 F(const coefs& a,long long x,long long y,long long z){
    return (i128)x*x*((i128)a[9]*x+a[8]*y+a[7]*z)
        +(i128)x*((i128)a[6]*y*y+(i128)a[5]*y*z+(i128)a[4]*z*z)
        +(i128)y*y*((i128)a[3]*y+a[2]*z)
        +(i128)z*z*((i128)a[1]*y+a[0]*z);
}
struct Bucket{int n=0;std::array<int,3> r{};};
struct Table{int p;std::vector<Bucket> arr;};
int mod(long long a,int p){int v=a%p;return v<0?v+p:v;}
int ipow(int a,int k,int p){int b=1;while(k){if(k&1)b=b*a%p;a=a*a%p;k/=2;}return b;}
Table make(const coefs& coeff,int p){
    std::vector<Bucket> root(p+1);
    assert(coeff[0]%p!=0);
    for(int t=0;t<=p;t++){
        const int x=t==p?1:t,y=t==p?0:1;
        for(int z=0;z<p;z++)if(F(coeff,x,y,z)%p==0){
            assert(root[t].n<3);root[t].r[root[t].n++]=z;
        }
    }
    Table tab{p,std::vector<Bucket>(p*p)};
    for(int a=0;a<p;a++)for(int b=0;b<p;b++){
        auto& v=tab.arr[a*p+b];
        if(a==0&&b==0){v.n=1;v.r[0]=0;continue;}
        int t=b?a*ipow(b,p-2,p)%p:p;
        v=root[t];for(int j=0;j<v.n;j++)v.r[j]=v.r[j]*(b?b:a)%p;
    }
    return tab;
}
int main(int argc,char** argv){
    coefs c; for(auto&v:c)std::cin>>v;int H=std::atoi(argv[1]);assert(H>0&&2*H<251*257);
    std::vector<int> ps={251,257,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73};
    std::vector<Table> tabs;for(int p:ps)if(c[0]%p)tabs.push_back(make(c,p));
    assert(tabs[0].p==251&&tabs[1].p==257);
    int u=ipow(251,255,257);uint64_t count=0,exact=0,found=0;
    // Projective sign: y>0 or y=0 and x>0; the point [0:0:1] is excluded by c[0]!=0.
    for(int y=0;y<=H;y++){
        auto n=tabs.size();int k[32],start=y? -H:1;
        for(size_t j=0;j<n;j++){int p=tabs[j].p;k[j]=mod(start,p)*p+y%p;}
        for(int x=start;x<=H;x++){
            int i;for(i=2;i<(int)n;i++){const auto &a=tabs[i];if(!a.arr[k[i]].n)break;}
            if(i==(int)n){
                const auto &a=tabs[0].arr[k[0]],&b=tabs[1].arr[k[1]];
                for(int m=0;m<a.n;m++)for(int h=0;h<b.n;h++){
                    int z=a.r[m]+251*mod((b.r[h]-a.r[m])*u,257);
                    if(z>H)z-=251*257;
                    if(z< -H||z>H)continue;
                    ++count;
                    for(i=2;i<(int)n;i++){
                        auto&tab=tabs[i];auto&bb=tab.arr[k[i]];int rem=mod(z,tab.p),r;
                        for(r=0;r<bb.n;r++)if(bb.r[r]==rem)break;
                        if(r==bb.n)break;
                    }
                    if(i==(int)n){++exact;if(F(c,x,y,z)==0 && std::gcd(std::gcd(x,y),z)==1){++found;std::cout<<"point "<<x<<" "<<y<<" "<<z<<"\n";}}
                }
            }
            for(size_t j=0;j<n;j++){auto p=tabs[j].p;k[j]+=p;if(k[j]>=p*p)k[j]-=p*p;}
        }
    }
    std::cout<<"B "<<H<<" CRT "<<count<<" exact "<<exact<<" points "<<found<<"\n";
}
