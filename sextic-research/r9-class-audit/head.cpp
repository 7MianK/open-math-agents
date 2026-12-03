// Direct binary Jacobi per surviving integer; no prime sieve or multiplicative recurrence.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
using U=unsigned __int128;using I=__int128;
int jacobi(unsigned a, unsigned b){int sign=1;assert(b%2);
 while(a){unsigned e=__builtin_ctz(a);a>>=e;
  if((e&1)&&((b%8)==3||(b%8)==5))sign=-sign;
  if((a&b&3)==3)sign=-sign;
  unsigned next=b%a;b=a;a=next;
 }
 return b==1?sign:0;
}
std::string dec(I i){if(i<0)return "-"+dec(-i);if(i<10)return std::to_string((int)i);return dec(i/10)+std::to_string((int)(i%10));}
int main(){const unsigned lim=200000000; const std::uint64_t scale=std::uint64_t(1)<<60;
 const U s=U(2)*37*1409*1663681*14134868843801ULL;const U D=4*s;
 unsigned pos=0,neg=0;I sum=0;
 for(unsigned n=1;n<=lim;n+=2){if(n%3==0||n%11==0||n%23==0||n%41==0||n%37==0)continue;
   int v=jacobi(D%n,n);
   if(v>0){++pos;sum+=scale/n;}else if(v<0){++neg;sum-=scale/n;}
 }
 std::cout<<lim<<' '<<pos<<' '<<neg<<' '<<dec(sum)<<' '<<scale<<'\n';
}
