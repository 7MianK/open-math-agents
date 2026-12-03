#define main point_scan_unused
#include "scan.cc"
#undef main
struct LineTable{int p;double ratio;std::vector<char> hit;};
LineTable mkt(const coefs& c,int p){
    int pp=p*p;
    std::vector<char> form(pp+p+1);
    std::vector<int> inv(p);for(int t=1;t<p;t++)inv[t]=ipow(t,p-2,p);
    auto mark=[&](int x,int y,int z){
        if(y)for(int a=0;a<p;a++)form[a*p+mod((-z-a*x)*inv[y],p)]=1;
        else if(x){int a=mod(-z*inv[x],p);for(int b=0;b<p;b++)form[a*p+b]=1;}
        if(x)form[pp+mod(-y*inv[x],p)]=1;
        else if(!y)for(int a=0;a<p;a++)form[pp+a]=1;
        if(!x)form[pp+p]=1;
    };
    for(int t=0;t<=p;t++)for(int s=0;s<p;s++){
        int x=t<p?t:1,y=t<p?1:0;
        if(F(c,x,y,s)%p==0)mark(x,y,s);
    }
    if(c[0]%p==0)mark(0,0,1);
    LineTable ret{p,0.,std::vector<char>(pp*p)};
    size_t count=0;
    for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int z=0;z<p;z++){
        bool hit;
        if(z)hit=form[((a*inv[z])%p)*p+(b*inv[z])%p];
        else if(b)hit=form[pp+(a*inv[b])%p];
        else hit=a?form[pp+p]:1;
        ret.hit[(a*p+b)*p+z]=hit;count+=hit;
    }
    ret.ratio=double(count)/ret.hit.size();return ret;
}
int main(int argc,char**argv){
    coefs c;for(auto&v:c)std::cin>>v;int H=std::atoi(argv[1]);std::vector<LineTable> tabs;
    for(int p=2;p<=131;p++){
        bool prime=true;for(int q=2;q*q<=p;q++)if(p%q==0)prime=false;
        if(prime)tabs.push_back(mkt(c,p));
    }
    std::sort(tabs.begin(),tabs.end(),[](const auto&a,const auto&b){return a.ratio<b.ratio;});
    uint64_t eligible=0,norm=0;
    for(int a=0;a<=H;a++)for(int b=(a==0?0:-H);b<=H;b++){
        std::array<int,40> base,rem;
        const int start=(!a&&!b)?1:-H;
        for(size_t i=0;i<tabs.size();i++){auto p=tabs[i].p;base[i]=(a%p*p+mod(b,p))*p;rem[i]=mod(start,p);}
        for(int cc=start;cc<=H;cc++){
            bool ok=true;
            for(unsigned i=0;i<tabs.size();i++){
                auto&p=tabs[i];int j=cc%p.p;if(j<0)j+=p.p;
                if(!p.hit[base[i]+j]){ok=false;break;}
            }
            if(ok){++eligible;if(std::gcd(std::gcd(a,b),cc)==1){std::cout<<a<<" "<<b<<" "<<cc<<"\n";norm++;}}
        }
    }
    std::cerr<<"line height "<<H<<" eligible "<<eligible<<" primitive "<<norm<<"\n";
}
