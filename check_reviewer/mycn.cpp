// Independent segmented sieve (no primesieve). Usage: ./mysv LO HI OUTPREFIX
// LO, HI multiples of 1e9. Emits, for each 1e9 chunk k in [LO,HI): my own re-creation of the
// chunk-file lines (c and t format), plus window-level "natural" statistics.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
typedef uint64_t u64;
static const u64 CH=1000000000ULL;
static const int ND=16; static const int Ds[ND]={2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100};

// ---------- sieve ----------
std::vector<u64> base;
void make_base(u64 lim){ std::vector<char> c(lim+1,1); c[0]=c[1]=0; for(u64 i=2;i*i<=lim;i++) if(c[i]) for(u64 j=i*i;j<=lim;j+=i) c[j]=0; for(u64 i=3;i<=lim;i++) if(c[i]) base.push_back(i); }
// callback per prime in increasing order
struct Proc;
template<class F> void sieve(u64 lo,u64 hi,F f){ // primes in [lo,hi), lo odd-handled
  if(lo<=2 && hi>2) f(2);
  if(lo<3) lo=3; if(!(lo&1)) lo++;
  const u64 SEG=1<<22; // odd numbers per segment
  std::vector<unsigned char> s(SEG);
  for(u64 L=lo; L<hi; L+=2*SEG){
    u64 H=std::min(hi, L+2*SEG); u64 n=(H-L+1)/2; // odds L, L+2, ..., < H
    memset(s.data(),1,n);
    for(u64 p:base){ u64 pp=p*p; if(pp>=H) break;
      u64 st; if(pp>=L) st=pp; else { u64 r=L%p; st= r? L+(p-r):L; if(!(st&1)) st+=p; }
      for(u64 j=(st-L)/2;j<n;j+=p) s[j]=0; }
    for(u64 j=0;j<n;j++) if(s[j]){ u64 q=L+2*j; if(q<hi) f(q); }
  }
}

#include <cmath>
int main(int argc,char**argv){
  u64 LO=strtoull(argv[1],0,10), X=strtoull(argv[2],0,10), N=strtoull(argv[3],0,10); unsigned __int128 C=strtoull(argv[4],0,10);
  make_base((u64)sqrtl((long double)X)+10);
  u64 last=0; double best=0; u64 bestN=0; u64 bestp=0; u64 Ntarget=631756194ULL;
  sieve(LO>3000?LO-3000:0,X,[&](u64 p){
    if(p>=LO && last){ u64 g=p-last; C+=(unsigned __int128)g*g; N++;
      if(N>=100){ double r=(double)C/((double)N*log((double)N)*log((double)N)); if(r>best){best=r;bestN=N;bestp=p;} }
      if(N==Ntarget){ printf("TARGET N=%llu p_{N+1}=%llu C_N=%llu ratio=%.10f\n",(unsigned long long)N,(unsigned long long)p,(unsigned long long)C,(double)C/((double)N*log((double)N)*log((double)N)));} }
    last=p; });
  printf("PART %llu %llu endN=%llu endC=%llu maxratio=%.10f at N=%llu p=%llu\n",(unsigned long long)LO,(unsigned long long)X,(unsigned long long)N,(unsigned long long)C,best,(unsigned long long)bestN,(unsigned long long)bestp);
}
