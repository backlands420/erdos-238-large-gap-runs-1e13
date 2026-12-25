// Deterministic Miller-Rabin (bases 2..37, valid for n < 3.3e24) block verifier.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 mulm(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powm(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulm(r,a,m);a=mulm(a,a,m);e>>=1;}return r;}
bool isp(u64 n){ if(n<2) return false; static const u64 B[12]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(u64 p:B){ if(n%p==0) return n==p; }
  u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  for(u64 a:B){ u64 x=powm(a,d,n); if(x==1||x==n-1) continue; bool ok=false; for(int r=1;r<s;r++){x=mulm(x,x,n); if(x==n-1){ok=true;break;}} if(!ok) return false; }
  return true; }
u64 nextp(u64 n){ do n++; while(!isp(n)); return n; }
u64 prevp(u64 n){ do n--; while(!isp(n)); return n; }
int main(int argc,char**argv){
  if(argv[1][0]=='T'){ // self test: count primes in [a,b)
    u64 a=strtoull(argv[2],0,10),b=strtoull(argv[3],0,10),c=0; for(u64 n=a;n<b;n++) if(isp(n)) c++; printf("count %llu\n",(unsigned long long)c); return 0; }
  if(argv[1][0]=='B'){ // block: D R start X
    u64 D=atoll(argv[2]),R=atoll(argv[3]),s=strtoull(argv[4],0,10),X=strtoull(argv[5],0,10);
    bool ok=isp(s); std::vector<u64> ps{ s }; u64 n=s;
    while(ps.size()<R){ n=nextp(n); ps.push_back(n);}  // nextp tests every integer
    u64 mg=~0ULL; for(size_t i=1;i<ps.size();i++){u64 g=ps[i]-ps[i-1]; if(g<mg) mg=g;}
    u64 gb=s-prevp(s), ga=nextp(ps.back())-ps.back();
    ok = ok && mg>D && gb<=D && ga<=D && ps.back()<=X;
    printf("D=%llu R=%llu start=%llu last=%llu mingap=%llu before=%llu after=%llu %s\n",(unsigned long long)D,(unsigned long long)R,(unsigned long long)s,(unsigned long long)ps.back(),(unsigned long long)mg,(unsigned long long)gb,(unsigned long long)ga,ok?"OK":"FAIL");
    return 0; }
  if(argv[1][0]=='G'){ // consecutive gaps starting at p: print p, and next k primes
    u64 p=strtoull(argv[2],0,10); int k=atoi(argv[3]); printf("isprime(%llu)=%d prev=%llu :",(unsigned long long)p,(int)isp(p),(unsigned long long)prevp(p)); u64 q=p; for(int i=0;i<k;i++){u64 r=nextp(q); printf(" +%llu",(unsigned long long)(r-q)); q=r;} printf("\n"); return 0; }
  return 1;
}
