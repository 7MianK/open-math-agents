// Integer upper and lower enclosures for the Euler-filtered character sum.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <gmp.h>

std::string decimal(__int128 value) {
    if (value<0) return "-"+decimal(-value);
    if (value<10) return std::to_string(static_cast<int>(value));
    return decimal(value/10)+std::to_string(static_cast<int>(value%10));
}
int main(int argc,char** argv) {
    const unsigned bound=argc==2 ? std::stoul(argv[1]) : 200000000;
    const std::uint64_t unit=UINT64_C(1)<<60;
    mpz_t disc;
    mpz_init_set_str(disc,"9807640628044086463831784",10);
    std::vector<int8_t> character(bound+1,2);
    std::vector<unsigned> primes;
    character[1]=1;
    __int128 sum=0;
    std::uint64_t positive=0,negative=0;
    for (unsigned n=1;n<=bound;++n) {
        if (character[n]==2) {
            primes.push_back(n);
            bool removed=n==3 || n==11 || n==23 || n==41;
            character[n]=removed ? 0 : mpz_kronecker_ui(disc,n);
        }
        int value=character[n];
        if (value==1) {sum+=unit/n;++positive;}
        if (value==-1) {sum-=unit/n;++negative;}
        if (n==1) continue;
        for (unsigned p:primes) {
            std::uint64_t k=static_cast<std::uint64_t>(n)*p;
            if (k>bound) break;
            character[k]=value*character[p];
            if (n%p==0) break;
        }
    }
    std::cout<<bound<<" "<<positive<<" "<<negative<<" "<<decimal(sum)<<" "<<unit<<"\n";
    mpz_clear(disc);
}
