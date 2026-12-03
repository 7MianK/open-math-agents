#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <cassert>
#include <gmpxx.h>
using namespace std;
using W=mpz_class;
using Row=array<W,4>;
struct ModTest {
    int m,cc;vector<int> classes;vector<unsigned char> present;
    int key(int a,int b,int c,int d){return ((a*cc+b)*cc+c)*cc+d;}
    bool accept(const Row& row){
        int j=0;
        for(const W& v:row)j=j*cc+classes[mpz_fdiv_ui(v.get_mpz_t(),m)];
        return present[j];
    }
};
int main(int argc,char**argv){
    if(argc!=2)return 1;
    ifstream tab(argv[1]);int t;tab>>t;array<array<vector<Row>,6>,2> special;
    for(auto& p:special)for(auto& list:p){int n;tab>>n;list.resize(n);for(Row&r:list)for(W&v:r)tab>>v;}
    vector<ModTest> tests(t);
    for(auto& s:tests){int n;tab>>s.m>>s.cc>>n;s.classes.resize(s.m);for(int&v:s.classes)tab>>v;
        s.present.resize(s.cc*s.cc*s.cc*s.cc);while(n--){int a,b,c,d;tab>>a>>b>>c>>d;s.present[s.key(a,b,c,d)]=1;}
    }
    assert(tab);W k;int m;
    while(cin>>k>>m){int at[2]={0,0};vector<pair<W,int>> bits;W chk=1;
        for(int j=0;j<m;j++){W p;int e;cin>>p>>e;W z=1;for(int i=0;i<e;i++)chk*=p;for(int i=0;i<e%6;i++)z*=p;
            if(p==2||p==3){at[p.get_ui()-2]=e%6;continue;}
            if(z!=1)bits.push_back({z,p%3==1?4:2});
        }
        assert(chk==k);vector<Row> rows;for(const auto&r:special[0][at[0]])for(const auto&s:special[1][at[1]]){
            Row v;for(int j=0;j<4;j++)v[j]=r[j]*s[j];rows.push_back(v);}
        for(auto [z,cols]:bits){vector<Row> n;n.reserve(rows.size()*cols);for(auto&r:rows)for(int j=0;j<cols;j++){
            auto v=r;v[j]*=z;n.push_back(v);}rows.swap(n);}
        unsigned count=0;vector<Row> live;
        for(const Row& r:rows){bool pass=true;for(auto&test:tests)if(!test.accept(r)){pass=false;break;}
            if(!pass)continue;
            count++; W z=3*r[2]*r[3],w=sqrt(z);
            if(w*w!=z)live.push_back(r);
        }
        cout<<k<<" "<<rows.size()<<" "<<count<<" "<<live.size();
        for(auto&r:live)for(auto&v:r)cout<<" "<<v;
        cout<<"\n";
    }
}
