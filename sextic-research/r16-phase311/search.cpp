#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using U = std::uint64_t;
using I = std::int64_t;

struct Local {
    int modulus;
    std::vector<unsigned char> allowed;
    int index(int b, int e, int c) const { return (b*modulus+e)*modulus+c; }
    Local(int m, int p, int k): modulus(m), allowed(m*m*m) {
        int check=1;
        for(int i=0;i<k;i++)check*=p;
        assert(check==m && k<=4-(p==3));
        std::vector<bool> images(m*m);
        std::vector<int> square(m), sixth(m);
        for(int i=0;i<m;++i) {
            square[i]=i*i%m;
            sixth[i]=square[i]*square[i]%m*square[i]%m;
        }
        for(int f=0;f<m;++f) for(int a=0;a<m;++a)
            images[((square[f]-square[a]+m)%m)*m+(sixth[f]-sixth[a]+m)%m]=true;
        for(int b=0;b<m;++b) for(int e=0;e<m;++e) for(int c=0;c<m;++c) {
            int d=(square[b]+square[e]-square[c]+m)%m;
            int n=(sixth[b]+sixth[e]+2*sixth[c])%m;
            allowed[index(b,e,c)]=d==0 || images[d*m+n];
        }
    }
};

struct BlockTable {
    int modulus, words;
    std::vector<U> entries;
    BlockTable(const Local &s, int height):
        modulus(s.modulus), words(height/64+1), entries(modulus*modulus*words) {
        for(int b=0;b<modulus;++b) for(int e=b;e<modulus;++e) {
            U *out=&entries[(b*modulus+e)*words];
            for(int c=1;c<=height;++c)
                if(s.allowed[s.index(b,e,c%modulus)]) out[c>>6]|=U(1)<<(c&63);
        }
    }
    const U *row(int b,int e) const {
        b%=modulus; e%=modulus;
        if(b>e) std::swap(b,e);
        return &entries[(b*modulus+e)*words];
    }
};

bool exact_sqrt(const mpz_class &x,mpz_class &root) {
    if(x<0 || !mpz_perfect_square_p(x.get_mpz_t()))return false;
    mpz_sqrt(root.get_mpz_t(),x.get_mpz_t());
    return true;
}
bool rational_sqrt(mpq_class x, mpq_class &out) {
    x.canonicalize();
    mpz_class u,v;
    if(!exact_sqrt(x.get_num(),u) || !exact_sqrt(x.get_den(),v)) return false;
    out=mpq_class(u,v); return true;
}
struct Counts {
    U pairs=0, filtered=0, primitive=0, positive=0, first=0, square_plus=0, square_minus=0, solutions=0;
};
void restore(int b,int e,int c,I d,const mpz_class &n,Counts &out,bool print=true) {
    assert(d>0);
    mpz_class D=d, z;
    mpz_class target=3*D*(4*n-D*D*D);
    if(!exact_sqrt(target,z))return;
    ++out.first;
    mpq_class f,a;
    bool plus=rational_sqrt(mpq_class(z+3*D*D,6*D),f);
    bool minus=rational_sqrt(mpq_class(z-3*D*D,6*D),a);
    if(plus)++out.square_plus;
    if(minus)++out.square_minus;
    if(!plus || !minus || a==0)return;
    ++out.solutions;
    if(print)std::cout<<"FOUND "<<a<<" "<<b<<" "<<e<<" "<<c<<" "<<c<<" "<<f<<std::endl;
}

int main(int argc,char**argv){
    if(argc!=2)return 1;
    int h=std::stoi(argv[1]); if(h<=0 || h>20000)return 1;
    std::vector<Local> local;
    for(auto [m,p,k]:std::vector<std::array<int,3>>{{16,2,4},{27,3,3},{7,7,1},{13,13,1},{19,19,1},{31,31,1},{17,17,1},{37,37,1},{43,43,1},{11,11,1},{23,23,1},{29,29,1},{41,41,1},{47,47,1},{53,53,1},{59,59,1},{61,61,1},{67,67,1},{73,73,1},{79,79,1},{83,83,1},{97,97,1}})local.emplace_back(m,p,k);
    // Restore planted pairs using a synthetic D,N for both integral and rational tests.
    Counts tests;
    I d=24;mpz_class n=15624;restore(0,0,0,d,n,tests,false); // f=5, a=1
    assert(tests.solutions==1);
    // f=129/2 and a=127/2 give integral d and n, since v2(d)=7.
    mpq_class f(129,2),a(127,2),fp=f*f,ap=a*a;
    mpq_class dn=(fp-ap),nn=fp*fp*fp-ap*ap*ap;
    assert(dn.get_den()==1 && nn.get_den()==1);
    restore(0,0,0,dn.get_num().get_si(),nn.get_num(),tests,false);assert(tests.solutions==2);
    std::cerr<<"scalar controls (5,1), (129/2,127/2) passed\n";
    std::vector<BlockTable> sieve;
    for(const auto &s:local) sieve.emplace_back(s,h);
    int words=h/64+1;
    std::vector<I> sq(h+1);
    std::vector<mpz_class> sixth(h+1);
    for(int x=1;x<=h;++x){sq[x]=I(x)*x; mpz_class v=sq[x];sixth[x]=v*v*v;}
    Counts out;
    std::vector<const U*> rows(sieve.size());
    for(int b=1;b<=h;++b)for(int e=b;e<=h;++e){
        ++out.pairs;
        for(unsigned i=0;i<sieve.size();++i)rows[i]=sieve[i].row(b,e);
        for(int j=0;j<words;++j){
            U mask=rows[0][j];
            for(unsigned i=1;i<rows.size() && mask;++i)mask&=rows[i][j];
            while(mask){
                int off=__builtin_ctzll(mask);mask&=mask-1;
                int c=j*64+off;assert(c>0 && c<=h);++out.filtered;
                if(std::gcd(b,std::gcd(c,e))!=1)continue;
                ++out.primitive;
                I D=sq[b]+sq[e]-sq[c];if(D<=0)continue;
                ++out.positive;
                restore(b,e,c,D,sixth[b]+sixth[e]+2*sixth[c],out);
            }
        }
    }
    std::cout<<"height "<<h<<" unordered-be "<<out.pairs<<" after-local "<<out.filtered<<" primitive "<<out.primitive<<" D-positive "<<out.positive<<" square-discriminant "<<out.first<<" F-square "<<out.square_plus<<" a-square "<<out.square_minus<<" positive-solutions "<<out.solutions<<"\n";
}
