#define main census_entry
#include "search.cpp"
#undef main
#include <gmpxx.h>
#include <random>

static mpz_class exactPower(unsigned x) {
    mpz_class value;
    mpz_ui_pow_ui(value.get_mpz_t(),x,6);
    return value;
}
static mpz_class integer(const Outer& value) {
    mpz_class q=uint64_t(value.quotient>>64);
    q<<=64;q+=uint64_t(value.quotient);
    return q*radix+value.residue;
}
int main() {
    PairTable remainders(311);
    Solver solver(remainders,maxBase);
    for(unsigned x=0;x<=maxBase;++x){
        const auto& value=solver.powers[x];
        if(value.residue>=radix || integer(value)!=exactPower(x))throw std::runtime_error("power versus GMP");
    }
    std::mt19937 gen(84365129); unsigned borrows=0,carries=0;
    for(unsigned i=0;i<100000;++i){
        unsigned x=gen()%(maxBase+1),y=gen()%(maxBase+1);if(x<y)std::swap(x,y);
        auto a=solver.powers[x],b=solver.powers[y];auto sum=a;sum+=b;auto diff=a-b;
        if(sum.residue>=radix||diff.residue>=radix||integer(sum)!=exactPower(x)+exactPower(y)||integer(diff)!=exactPower(x)-exactPower(y))throw std::runtime_error("arithmetic versus GMP");
        borrows+=a.residue<b.residue;carries+=a.residue+b.residue>=radix;
    }
    Outer sum;for(unsigned i=0;i<5;++i)sum+=solver.powers[maxBase];
    if(integer(sum)!=5*exactPower(maxBase))throw std::runtime_error("largest auxiliary sum");
    std::cout<<"GMP verified all "<<maxBase+1<<" powers, 100000 pairs of sums/differences ("<<carries<<" carries and "<<borrows<<" borrows), and the largest five-term sum.\n";
    for(unsigned b=0;b<5;++b){
        unsigned i=0;Tuple planted{};
        for(;i<3 && partitions[b][i];++i){
            unsigned x=42;
            for(unsigned j=0;j<3;++j)if(partitions[b][i]&(1U<<j))x/=primes[j];
            if(i==0)x*=1+42*((2987654/x-1)/42);
            planted[i]=x;
        }
        for(unsigned j=i;j<5;++j)planted[j]=42*(129+37*(j-i));
        Outer target;mpz_class expected=0;
        for(unsigned x:planted){target+=solver.powers[x];expected+=exactPower(x);}
        if(integer(target)!=expected || mpz_sizeinbase(expected.get_mpz_t(),2)<=128)throw std::runtime_error("planted target width");
        unsigned biggest=*std::max_element(planted.begin(),planted.end());Stats st;
        auto hit=solver.primitive(target,biggest,st,b);
        if(!hit)throw std::runtime_error("missing planted wide partition");
        mpz_class recovered=0;for(auto z:*hit)recovered+=exactPower(z);
        if(recovered!=expected||hit->front()==0)throw std::runtime_error("GMP witness verification");
        std::cout<<"positive partition "<<b<<" ("<<mpz_sizeinbase(expected.get_mpz_t(),2)<<" bits) = "<<expected<<" using";
        for(auto z:*hit)std::cout<<' '<<z;std::cout<<'\n';
    }
}
