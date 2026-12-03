#include "finite_cubic.hpp"
#include <cassert>

using Triple=std::array<int,3>;
Triple normalize(Triple a,const Local &l) {
    for(int &v:a)v=residue(v,l.p);
    for(int v:a)if(v) {
        for(int &w:a)w=w*l.inverse[v]%l.p;
        return a;
    }
    std::abort();
}
Triple native_add(Triple a, Triple b, int k,const Local &l) {
    int p=l.p;
    if(a==b) {
        auto [x,y,z]=a;
        int x3=power(x,3,p),y3=power(y,3,p);
        return normalize({-y*(2*x3+y3),x*(x3+2*y3),z*(x3-y3)},l);
    }
    int alpha=0,beta=0;
    for(int i=0;i<3;++i) {
        int c=i==2 ? -k:1;
        alpha=residue(alpha+std::int64_t(c)*a[i]*a[i]*b[i],p);
        beta=residue(beta+std::int64_t(c)*b[i]*b[i]*a[i],p);
    }
    return normalize({beta*a[1]-alpha*b[1],beta*a[0]-alpha*b[0],beta*a[2]-alpha*b[2]},l);
}
Triple from_weierstrass(Point z, int k,const Local &l) {
    if(z.x<0)return normalize({1,-1,0},l);
    return normalize({36*k+z.y,36*k-z.y,6*z.x},l);
}
int main() {
    int checks=0,zero_x=0,identity=0;
    for(int p=5;p<=73;++p)if(prime(p)) {
        auto l=field(p);
        for(int x=0;x<p;++x)for(int y=0;y<p;++y) {
            int k=(power(x,3,p)+power(y,3,p))%p;
            if(!k)continue;
            Triple initial=normalize({x,y,1},l), a=normalize({1,-1,0},l);
            Point m,base=from_cubic(x,y,k,l);
            for(int n=1;n<=15;++n) {
                a=native_add(a,initial,k,l);
                m=add(m,base,l);
                assert(a==from_weierstrass(m,k,l));
                if(m.x==0)++zero_x;
                if(m.x<0)++identity;
                ++checks;
            }
        }
    }
    std::cout<<"native plane chord vs Weierstrass checks="<<checks<<" finite X=0 cases="
             <<zero_x<<" identity cases="<<identity<<'\n';
}
