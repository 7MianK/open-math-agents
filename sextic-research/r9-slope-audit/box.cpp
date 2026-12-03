// Independently use a two-modulus wheel, and visit its acceptable numerators by blocks.
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <numeric>
#include <utility>
#include <vector>
#include <string>
struct Test{int m;std::vector<std::string> ok;};
int main(int argc,char** argv){
 assert(argc==4);int H=std::stoi(argv[1]);assert(H<1100000);std::ifstream maps(argv[2]),den(argv[3]);std::vector<Test> tables;
 for(int m;maps>>m;){Test t{m,{}};for(int i=0;i<m;i++){std::string s;maps>>s;assert((int)s.size()==m);t.ok.push_back(s);}tables.push_back(t);}
 auto extract=[&](int m){auto it=std::find_if(tables.begin(),tables.end(),[m](auto const&t){return t.m==m;});assert(it!=tables.end());Test t=*it;tables.erase(it);return t;};
 auto q=extract(49),r=extract(128);int W=q.m*r.m;std::vector<std::vector<int>> wheel(W);
 for(int b=0;b<W;b++)for(int a=1;a<=W;a++)if(q.ok[b%q.m][a%q.m]=='1' && r.ok[b%r.m][a%r.m]=='1')wheel[b].push_back(a);
 for(int b;den>>b;){assert(b<=H);std::vector<std::pair<int,const char*>> rows;
   for(auto const&t:tables)rows.emplace_back(t.m,t.ok[b%t.m].data());
   for(int base=0;base<H;base+=W)for(int res:wheel[b%W]){
       int a=base+res;if(a>H)break;
       bool pass=true;for(auto const& [m,p]:rows)if(p[a%m]=='0'){pass=false;break;}
       if(pass&&std::gcd(a,b)==1)std::cout<<a<<' '<<b<<'\n';
   }
 }
}
