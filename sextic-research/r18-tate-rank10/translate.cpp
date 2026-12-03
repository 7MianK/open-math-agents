#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <vector>
using namespace std;
struct frac {short n; unsigned short d;};
struct local {
 int m,p; vector<int> inv,pw,scalar,h;vector<char> sixth,ok;
 explicit local(int mod):m(mod),p(2),inv(m,-1),pw(m),sixth(m),ok(2*m){
  while(m%p)++p;
  for(int x=0;x<m;++x){int s=x*x%m;s=s*s%m*x%m*x%m;pw[x]=s;sixth[s]=1;
   if(x%p)for(int i=1;i<m;++i)if(i*x%m==1){inv[x]=i;break;}
  }
 }
 int norm(int n)const {n%=m;return n<0?n+m:n;}
 int key(int n,int d)const{
  n=norm(n);d%=m;
  return inv[d]>=0?n*inv[d]%m:m+d*inv[n]%m;
 }
 bool make(int M,const vector<int>& offsets){
  h=offsets;fill(ok.begin(),ok.end(),false);bool any=false;
  for(int k=0;k<2*m;++k){int n=k<m?k:1,d=k<m?1:k-m;
   if(k>=m && d%p)continue;
   int sum=0;for(int a:h)sum+=pw[(M*n+a*d)%m];
   ok[k]=sixth[sum%m];any|=ok[k];
  }return any;
 }
};
int main(int ac,char**av){
 if(ac!=3)return 1;int H=stoi(av[2]);if(H>32000)return 2;
 ifstream fin(av[1]);string line;getline(fin,line);istringstream first(line);int mod;vector<local> tabs;
 while(first>>mod)tabs.emplace_back(mod);
 vector<vector<frac>> bucket(42*14*20);int inv42[42]={};
 for(int d=1;d<42;++d)for(int n=1;n<42;++n)if(n*d%42==1)inv42[d]=n;
 long long total=0,pre=0,cand=0,coverage=0,unbounded=0,nsh=0;map<int,int> fails;
 for(int d=1;d<=H;++d)if(gcd(d,42)==1)for(int n=-H;n<=H;++n)if(gcd(abs(n),d)==1){
  int a=(n%42+42)*inv42[d%42]%42;
  int b=tabs[4].key(n,d),c=tabs[5].key(n,d);
  bucket[(a*14+b)*20+c].push_back({(short)n,(unsigned short)d});++total;
 }
 int ix,k;
 while(fin>>ix>>k){
  int firstbad=0;int rs[3];++nsh;
  for(size_t i=0;i<tabs.size();++i){
   int M;fin>>M;vector<int> h(k);for(int&t:h)fin>>t;
   if(firstbad)continue;
   auto &t=tabs[i];if(!t.make(M,h)){firstbad=t.m;continue;}
   if(i<3){
    int found=-1;
    for(int a=0;a<t.p;++a){int zeros=0;for(int v:h)zeros+=(M*a+v)%t.p==0;if(zeros==k-1)found=a;}
    if(found<0){cerr<<"wrong small-prime mask"<<endl;return 3;}rs[i]=found;
   }
  }
  if(firstbad){++fails[firstbad];continue;}++unbounded;
  int a=0;while(a%2!=rs[0]||a%3!=rs[1]||a%7!=rs[2])++a;
  for(int b=0;b<14;++b)if(tabs[4].ok[b])for(int c=0;c<20;++c)if(tabs[5].ok[c]){
   auto &batch=bucket[(a*14+b)*20+c];pre+=batch.size();
   for(auto w:batch){
    bool ok=tabs[3].ok[tabs[3].key(w.n,w.d)];
    for(size_t i=6;ok && i<tabs.size();++i)ok=tabs[i].ok[tabs[i].key(w.n,w.d)];
    if(ok){cout<<"candidate "<<ix<<" "<<w.n<<" "<<w.d<<'\n';++cand;}
   }
  }
 }
 cout<<"shapes_including_control "<<nsh<<" everywhere_tested_survivors "<<unbounded<<" rational_shifts_coprime_denominator "<<total<<" in_allowed_buckets "<<pre<<" transverse_candidates "<<cand<<'\n';
 for(auto [p,n]:fails)cout<<"single_local_obstruction "<<p<<" "<<n<<'\n';
}
