#include <gmpxx.h>
#include <cassert>
#include <iostream>
using Z=mpz_class;
Z power(const Z& n,unsigned k){Z r;mpz_pow_ui(r.get_mpz_t(),n.get_mpz_t(),k);return r;}
Z root(const Z& n,unsigned k){Z r;mpz_root(r.get_mpz_t(),n.get_mpz_t(),k);return r;}
int main(){
    const Z H=100000,L=3*power(H,6);
    const Z scale=power(10,5000);
    for(int q : {2,65,4097}){
        const unsigned long b=q==2?4:1,c=q==2?5:(q==65?4:16),Q=q==2?896:(q==65?1365:86037);
        const Z B=power(8*b*c*c*L*Q*Q,50);
        Z n=root(q*power(scale,6),6),den=scale;
        Z pp=0,pc=1,dp=1,dc=0;
        unsigned count=0;
        while(dc<=B){
            assert(den>0);
            Z a=n/den,rem=n-a*den;
            n=den;den=rem;
            Z p=pp+a*pc,h=dp+a*dc;
            pp=pc;pc=p;dp=dc;dc=h;
            ++count;
            if(dc<=B && count%2==0){
                const Z R=power(pc,6)-q*power(dc,6);
                assert(R>0);
                if(R<=L){const Z g=root(L/R,6);std::cout<<"row "<<q<<' '<<pc<<' '<<dc<<' '<<R<<' '<<g<<' '<<pc*g<<"\n";}
            }
        }
        // Endpoints of the cylinder containing exactly this CF prefix.
        const Z u=power(pc,6)-q*power(dc,6);
        const Z v=power(pc+pp,6)-q*power(dc+dp,6);
        assert(sgn(u)*sgn(v)==-1);
        assert(abs(pc*dp-pp*dc)==1 && dp<=B && B<dc);
        const Z cutoff=root(power(H,36)/power(q,5),24);
        std::cout<<"cut "<<q<<' '<<cutoff<<' '<<count<<"\n";
    }
}
