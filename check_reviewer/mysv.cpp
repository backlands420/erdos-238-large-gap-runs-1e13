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
// ---------- per-chunk re-creation ----------
struct Chunk{
  long k; u64 a,b,cnt=0,first=0,last=0,prev2=0; std::vector<u64> scnt,ss2; std::vector<u64> hist; std::vector<u64> th;
  u64 G=0,E=0,L=0,maxh=0,maxp=0;
  u64 pre[ND],cur[ND],curst[ND],bad[ND]; bool seen[ND]; u64 best[ND]; std::vector<std::pair<u64,u64>> rec[ND];
  Chunk(long kk):k(kk),a(kk*CH),b(kk*CH+CH),scnt(100,0),ss2(100,0),hist(4096,0),th(2048,0){for(int d=0;d<ND;d++){pre[d]=cur[d]=curst[d]=bad[d]=best[d]=0;seen[d]=false;}}
  void add(u64 p){
    int s=(p-a)/(CH/100); scnt[s]++;
    if(cnt>=2){ u64 d1=last-prev2,d2=p-last; if(d2>d1)G++; else if(d2<d1)L++; else {E++; th[d1<2048?d1:2047]++; if(d1>maxh){maxh=d1;maxp=prev2;}} }
    if(cnt==0){ first=p; for(int d=0;d<ND;d++){cur[d]=1;curst[d]=p;} }
    else { u64 g=p-last; ss2[s]+=g*g; hist[g<4096?g:4095]++;
      for(int d=0;d<ND;d++){ if(g>(u64)Ds[d]) cur[d]++; else { bad[d]++; if(!seen[d]){pre[d]=cur[d];seen[d]=true;} else if(cur[d]>best[d]){best[d]=cur[d];rec[d].push_back({curst[d],cur[d]});} cur[d]=1; curst[d]=p; } } }
    prev2=last; last=p; cnt++;
  }
  void write(const char*pfx){
    char fn[600]; snprintf(fn,600,"%s_c%06ld.txt",pfx,k); FILE*f=fopen(fn,"w");
    fprintf(f,"K %ld %llu %llu %llu %llu %llu\n",k,(unsigned long long)a,(unsigned long long)b,(unsigned long long)cnt,(unsigned long long)first,(unsigned long long)last);
    for(int s=0;s<100;s++) fprintf(f,"S %d %llu %llu\n",s,(unsigned long long)scnt[s],(unsigned long long)ss2[s]);
    for(int g=0;g<4096;g++) if(hist[g]) fprintf(f,"H %d %llu\n",g,(unsigned long long)hist[g]);
    for(int d=0;d<ND;d++){ fprintf(f,"F %d %d %llu %llu %llu %llu %zu\n",Ds[d],(int)seen[d],(unsigned long long)pre[d],(unsigned long long)cur[d],(unsigned long long)curst[d],(unsigned long long)bad[d],rec[d].size());
      for(auto&r:rec[d]) fprintf(f,"R %d %llu %llu\n",Ds[d],(unsigned long long)r.first,(unsigned long long)r.second); }
    fprintf(f,"E\n"); fclose(f);
    snprintf(fn,600,"%s_t%06ld.txt",pfx,k); f=fopen(fn,"w");
    fprintf(f,"K %ld %llu %llu %llu %llu %llu %llu %llu\n",k,(unsigned long long)a,(unsigned long long)b,(unsigned long long)cnt,(unsigned long long)first,(unsigned long long)f2,(unsigned long long)prev2,(unsigned long long)last);
    fprintf(f,"C %llu %llu %llu %llu %llu\n",(unsigned long long)G,(unsigned long long)E,(unsigned long long)L,(unsigned long long)maxh,(unsigned long long)maxp);
    for(int h=0;h<2048;h++) if(th[h]) fprintf(f,"T %d %llu\n",h,(unsigned long long)th[h]);
    fprintf(f,"E\n"); fclose(f);
  }
  u64 f2=0;
};
int main(int argc,char**argv){
  u64 LO=strtoull(argv[1],0,10), HI=strtoull(argv[2],0,10); const char*pfx=argv[3];
  u64 M=3000; make_base((u64)sqrtl((long double)(HI+M))+10);
  // window natural stats: primes p in [LO,HI)
  std::vector<u64> buf; // last few primes
  u64 pprev=0, ppprev=0; // previous primes (any)
  // natural window stats
  u64 wcnt=0, wS2=0, wmaxg=0, wmaxgp=0; u64 wG=0,wE=0,wL=0, wmaxtie=0, wmaxtiep=0;
  u64 run[ND],runst[ND],wbest[ND],wbestst[ND]; for(int d=0;d<ND;d++){run[d]=0;runst[d]=0;wbest[d]=0;wbestst[d]=0;}
  // triples: need p_n in window; triple completes when p_{n+2} arrives
  Chunk* ch=nullptr; long curk=-1;
  auto on=[&](u64 p){
    // triple (ppprev,pprev,p): p_n=ppprev
    if(ppprev && ppprev>=LO && ppprev<HI){ u64 d1=pprev-ppprev,d2=p-pprev; if(d2>d1)wG++; else if(d2<d1)wL++; else {wE++; if(d1>wmaxtie){wmaxtie=d1;wmaxtiep=ppprev;}} }
    if(p>=LO && p<HI){
      wcnt++;
      if(pprev){ u64 g=p-pprev; wS2+=g*g; if(g>wmaxg){wmaxg=g;wmaxgp=pprev;} }
      for(int d=0;d<ND;d++){
        if(run[d]==0){run[d]=1;runst[d]=p;}
        else if(p-pprev>(u64)Ds[d]) run[d]++;
        else {run[d]=1;runst[d]=p;}
        if(run[d]>wbest[d]){wbest[d]=run[d];wbestst[d]=runst[d];}
      }
      long k=p/CH;
      if(k!=curk){ if(ch){ch->write(pfx); delete ch;} ch=new Chunk(k); curk=k; }
      ch->add(p); if(ch->cnt==2) ch->f2=p;
    }
    ppprev=pprev; pprev=p;
  };
  sieve(LO-M, HI+M, on);
  if(ch){ch->write(pfx); delete ch;}
  char fn[600]; snprintf(fn,600,"%s_win.txt",pfx); FILE*f=fopen(fn,"w");
  fprintf(f,"WIN %llu %llu cnt %llu S2 %llu maxgap %llu at %llu G %llu E %llu L %llu maxtie %llu at %llu\n",(unsigned long long)LO,(unsigned long long)HI,(unsigned long long)wcnt,(unsigned long long)wS2,(unsigned long long)wmaxg,(unsigned long long)wmaxgp,(unsigned long long)wG,(unsigned long long)wE,(unsigned long long)wL,(unsigned long long)wmaxtie,(unsigned long long)wmaxtiep);
  for(int d=0;d<ND;d++) fprintf(f,"RUN %d %llu %llu\n",Ds[d],(unsigned long long)wbest[d],(unsigned long long)wbestst[d]);
  fclose(f);
  return 0;
}
