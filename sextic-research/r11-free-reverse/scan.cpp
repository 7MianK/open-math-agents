#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using U=uint64_t;
using W=__uint128_t;
W pow6(U n){W c=W(n)*n*n;return c*c;}
std::string out(W n){if(!n)return "0";std::string s;while(n){s+=char('0'+n%10);n/=10;}std::reverse(s.begin(),s.end());return s;}
U inv(U a,U m){for(U j=1;j<m;j++)if(j*a%m==1)return j;std::abort();}
struct Classes{U m=1;std::vector<U> roots={0};};
void append(Classes& c,int p,bool exc){
    U q=exc?U(pow6(p)):p;std::vector<U> s;
    if(exc){for(U x=1;x<q;x++)if(std::gcd(x,q)==1 && pow6(x)%q==1)s.push_back(x);}
    else s.push_back(0);
    U iv=inv(c.m%q,q);std::vector<U> cc;
    for(auto old:c.roots)for(auto b:s)cc.push_back(old+c.m*(((b+q-old%q)*iv)%q));
    c.m*=q;c.roots=std::move(cc);
}
struct Branch{Classes A,B;};
struct Local{int p,m;std::vector<std::vector<bool>> ok;};
std::vector<Local> makeL(){
    std::vector<Local> ret;
    for(int p=2;p<=313;p++){
        bool prime=true;for(int i=2;i*i<=p;i++)if(p%i==0)prime=false;if(!prime)continue;
        int m=p==2?8:p==3?9:p;
        int precision=(p==2||p==3)?3*m:p;
        std::vector<std::vector<bool>> v(6,std::vector<bool>(m));
        bool haszero=false;
        auto inspect=[&](int a,int b){
            W n=pow6(a)+pow6(b)+pow6(a+b);
            int e=0;while(n%p==0){n/=p;++e;}
            if(e && p>3){haszero=true;return;}
            int u=n%m;
            for(int j=1;j<m;j++)if(j%p)v[e%6][u*U(pow6(j)%m)%m]=true;
        };
        for(int a=0;a<precision;a++)inspect(a,1);
        if(p<=3)for(int b=0;b<precision;b+=p)inspect(1,b);else inspect(1,0);
        if(!haszero)ret.push_back({p,m,v});
    }
    return ret;
}
int main(int argc,char** argv){
    if(argc!=3)return 2;
    U low=std::stoull(argv[1]),cap=std::stoull(argv[2]);assert(cap<=1000000);
    std::vector<Branch> bs;
    for(int mask=0;mask<4;mask++){
        Branch b;for(int p:{2,3,7}){
            bool exc=(p==7||(p==2&&bool(mask&1))||(p==3&&bool(mask&2)));
            append(b.A,p,exc);append(b.B,p,!exc);
        }
        bs.push_back(std::move(b));
    }
    const W base=pow6(42);
    auto local=makeL();
    std::vector<U> counts(local.size()+1);
    std::vector<W> powers(cap+1);for(U i=1;i<=cap;i++)powers[i]=pow6(i);
    U total=0,notadd=0;
    for(U f=std::max(low,U(2));f<=cap;f++){
        if(std::gcd(f,U(42))!=1)continue;
        for(auto &br:bs){
            for(U ra:br.A.roots){
                U start=ra*f%br.A.m;
                for(U a=start?start:br.A.m;a<f;a+=br.A.m){
                    for(U rb:br.B.roots){
                        U bst=rb*f%br.B.m;
                        for(U b=bst?bst:br.B.m;b<f;b+=br.B.m){
                            if(std::gcd(std::gcd(a,b),f)!=1||powers[a]+powers[b]>=powers[f])continue;
                            ++total;if(a+b!=f)++notadd;
                            W r=(powers[f]-powers[a]-powers[b])/base;
                            assert(r*base==powers[f]-powers[a]-powers[b]);
                            size_t j=0;
                            for(auto &L:local){
                                W u=r;int e=0;while(u%L.p==0){u/=L.p;e++;}
                                if(!L.ok[e%6][u%L.m])break;
                                j++;
                            }
                            counts[j]++;
                            if(j==local.size())std::cout<<f<<" "<<a<<" "<<b<<" "<<out(r)<<"\n";
                        }
                    }
                }
            }
        }
    }
    std::cerr<<"raw "<<total<<" nonadd "<<notadd<<" stages";
    for(size_t i=0;i<local.size();i++)std::cerr<<" "<<local[i].p<<":"<<counts[i];
    std::cerr<<" survive "<<counts.back()<<"\n";
}
