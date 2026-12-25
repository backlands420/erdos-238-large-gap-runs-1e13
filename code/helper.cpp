// helper.cpp (primesieve): 
//  ./helper nth START M      -> prints the M-th prime >= START (M>=1)
//  ./helper csum X0 PREV M   -> sum of squared gaps for the first M primes >= X0, first gap measured from PREV; prints sum, max gap, last prime
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
typedef uint64_t u64;
int main(int argc,char**argv){
  if(!strcmp(argv[1],"nth")){ u64 s=strtoull(argv[2],0,10), m=strtoull(argv[3],0,10); primesieve::iterator it(s); u64 p=0; for(u64 i=0;i<m;i++) p=it.next_prime(); printf("%llu\n",(unsigned long long)p); }
  else { u64 x0=strtoull(argv[2],0,10), prev=strtoull(argv[3],0,10), m=strtoull(argv[4],0,10); primesieve::iterator it(x0); u64 S=0,G=0,p=prev; for(u64 i=0;i<m;i++){ u64 q=it.next_prime(); u64 g=q-p; S+=g*g; if(g>G)G=g; p=q; } printf("%llu %llu %llu\n",(unsigned long long)S,(unsigned long long)G,(unsigned long long)p); }
  return 0;
}
