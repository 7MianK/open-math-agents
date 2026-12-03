#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using W=uint64_t;
W six(W x){return x*x*x*x*x*x;}
struct Test{
    int m;vector<uint8_t> ok;double density;
    Test(int m_,int q):m(m_),ok(m){
        vector<int> u;vector<uint8_t> see(m);
        for(int a=0;a<m;a++){int r=(int)(W(a)*a%m*a%m*a%m*a%m*a%m);if(!see[r])u.push_back(r);see[r]=1;}
        for(int x:u)for(int y:u)ok[(x+W(m)*q-W(q)*y)%m]=1;
        density=double(accumulate(ok.begin(),ok.end(),0))/m;
    }
};
int main(int argc,char**argv){
    assert(argc==4);int H=stoi(argv[1]),q=stoi(argv[2]);ofstream out(argv[3]);assert(H<=1300);
    vector<int> mods={64,256,512,27,81,243,625,3125,49,343,169,2197,361,841,961,1369,1849,3481};
    for(int n=5;n<=401;++n){bool pr=true;for(int p=2;p*p<=n;++p)if(n%p==0){pr=false;break;}if(pr)mods.push_back(n);}
    vector<Test> tests;for(int m:mods){Test t(m,q);if(t.density<1)tests.push_back(t);}
    sort(tests.begin(),tests.end(),[](const Test&a,const Test&b){return a.density<b.density;});
    vector<W> v(H+1);for(int a=1;a<=H;++a)v[a]=six(a);
    W cnt=0,filtered=0;
    for(int a=1;a<=H;++a)for(int b=a;b<=H;++b)for(int c=b;c<=H;++c){
        ++cnt;W n=v[a]+v[b]+v[c];bool ok=true;
        for(const auto& t:tests)if(!t.ok[n%t.m]){ok=false;break;}
        if(ok){++filtered;out<<a<<" "<<b<<" "<<c<<" "<<n<<"\n";}
    }
    cout<<q<<" "<<H<<" "<<cnt<<" "<<tests.size()<<" "<<filtered<<"\n";
}
