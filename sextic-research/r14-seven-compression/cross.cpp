#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <unordered_map>
#include <gmpxx.h>
using namespace std;
using Big=mpz_class;using Key=uint64_t;
const int primes[]={7,13,19,31,37,43,61,67,73};
vector<vector<unsigned>> classes;
void initialize(){for(int p:primes){vector<unsigned> log(p,99);int root=1;
    for(;;){++root;int x=1;int j=0;do{x=x*root%p;j++;}while(x!=1);if(j==p-1)break;}
    int x=1;for(int j=0;j<p-1;j++){log[x]=j%6;x=x*root%p;}
    classes.push_back(log);}}
Key signature(const Big& n){
    Key k=0;for(int i=0;i<9;i++){const unsigned p=primes[i];unsigned unit=mpz_fdiv_ui(n.get_mpz_t(),p),exp=0;
        if(!unit){Big q=n;do{mpz_divexact_ui(q.get_mpz_t(),q.get_mpz_t(),p);++exp;unit=mpz_fdiv_ui(q.get_mpz_t(),p);}while(!unit);}
        k=k*36+(exp%6)*6+classes[i][unit];}
    return k;}
struct Target{Big n;int source;array<int,3> base;};
Big sixth(long a){Big r;mpz_ui_pow_ui(r.get_mpz_t(),a,6);return r;}
bool ratio(const Big& a,const Big& b,Big& en,Big& ed){
    Big common,nm,dm;mpz_gcd(common.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    mpz_divexact(nm.get_mpz_t(),a.get_mpz_t(),common.get_mpz_t());mpz_divexact(dm.get_mpz_t(),b.get_mpz_t(),common.get_mpz_t());
    return mpz_root(en.get_mpz_t(),nm.get_mpz_t(),6)&&mpz_root(ed.get_mpz_t(),dm.get_mpz_t(),6);
}
int main(int argc,char**argv){
    initialize();ifstream in(argv[1]);int n;in>>n;unordered_map<Key,vector<Target>> table;
    for(int j=0;j<n;j++){Target t;in>>t.n>>t.source>>t.base[0]>>t.base[1]>>t.base[2];table[signature(t.n)].push_back(t);}
    int num;in>>num;uint64_t examined=0,actual=0,matched=0,hits=0,paint=0;Big k=0,common=0,nm=0,dm=0,en=0,ed=0;
    for(int i=0;i<num;i++){
        int size;in>>size;vector<int> p(size);vector<Big> pw(size);
        for(int j=0;j<size;j++){in>>p[j];pw[j]=sixth(p[j]);}
        vector<int> even;for(int j=0;j<size;j++)if(p[j]%2==0)even.push_back(j);Big R=pw[even.back()]-pw[even[1]]-pw[even[0]];assert(R>0&&R%64==0);
        // Embed a positive triple and a non-integral global scale in every pool.
        Big control=R/64*117649;Key controlkey=signature(control);bool plant=false;
        for(int f=1;f<size;f++)for(int u=0;u<f;u++){Big diff=pw[f]-pw[u];
            for(int v=0;v<=u;v++){++examined;k=diff-pw[v];if(k<=0)break;
                actual++;Key key=signature(k);
                if(key==controlkey && k==R){Big a,b;assert(ratio(k,control,a,b)&&a==2&&b==7);plant=true;}
                auto found=table.find(key);if(found==table.end())continue;
                for(const auto&t:found->second){matched++;
                    if(!ratio(k,t.n,en,ed))continue;
                    for(int x:t.base)cout<<en*x<<" ";cout<<ed*p[u]<<" "<<ed*p[v]<<" = "<<ed*p[f]<<" source "<<t.source<<" donor "<<i<<"\n";++hits;
                }
            }
        }
        assert(plant);paint++;
    }
    cout<<"positive triples "<<actual<<" matching valuation and unit classes "<<matched<<" exact identities "<<hits<<" planted checks "<<paint<<"\n";
}
