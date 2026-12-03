#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
struct Local {
    int p;
    vector<vector<unsigned char>> ok;
};
int residue(long long a,int p){int z=a%p;return z<0?z+p:z;}
int power(long long a,int n,int p){long long r=1;while(n){if(n%2)r=r*a%p;a=a*a%p;n/=2;}return r;}
Local local(long long num,long long den,int p){
    int k= num%p*power(den%p,p-2,p)%p;
    vector<bool> sq(p),ok(p);
    for(int i=0;i<p;i++)sq[i*i%p]=true;
    for(int b=0;b<p;b++){
        int bs=b*b%p;
        if(bs==1) {ok[b]=true;continue;}
        for(int a=0;a<p;a++){
            int as=a*a%p, fs=residue(as+bs-1,p);
            if(sq[fs] && residue(1LL*(as-1)*(bs-1)*(as+bs)-k,p)==0) {ok[b]=true;break;}
        }
    }
    Local l={p,vector<vector<unsigned char>>(p,vector<unsigned char>(p,1))};
    for(int v=1;v<p;v++)for(int u=0;u<p;u++)l.ok[v][u]=ok[u*power(v,p-2,p)%p];
    return l;
}
int main(int argc,char**argv){
    if(argc!=5)return 1;
    const int bound=atoi(argv[1]),id=atoi(argv[2]);long long n=atoll(argv[3]),d=atoll(argv[4]);
    vector<Local> ls;
    for(int p:{7,13,19,31,11,17,23,29,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179})
      if(d%p)ls.push_back(local(n,d,p));
    const int p=ls[0].p;
    for(int v=1;v<=bound;v++){
        vector<const unsigned char*> row;for(auto& l:ls)row.push_back(l.ok[v%l.p].data());
        int last=4*v/3;
        for(int r=0;r<p;r++)if(row[0][r]){
          for(int u=v+1+(r+p-(v+1)%p)%p;u<=last;u+=p){
            bool ok=true;
            for(size_t j=1;j<ls.size();j++)if(!row[j][u%ls[j].p]){ok=false;break;}
            if(ok && gcd(u,v)==1)cout<<id<<" "<<u<<" "<<v<<"\n";
          }
        }
    }
}
