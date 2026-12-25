// pg.cpp: one pass over primes in chunks for Erdos #233 (squared gaps) and #238 (runs of large gaps).
// Usage: ./pg CHUNK NCHUNKS OUTDIR   (chunk k covers [k*CHUNK, (k+1)*CHUNK)); existing chunk files are skipped.
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <string>
#include <sys/stat.h>
typedef uint64_t u64;
static const int ND=16; static const int Ds[ND]={2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100};
static const int NSUB=100; static const int HMAX=4096;
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage\n");return 1;}
  u64 CH=strtoull(argv[1],0,10); long NC=atol(argv[2]); std::string od=argv[3];
  mkdir(od.c_str(),0755);
  #pragma omp parallel for schedule(dynamic,1)
  for(long k=0;k<NC;k++){
    char fn[512],tmp[512]; snprintf(fn,512,"%s/c%06ld.txt",od.c_str(),k); snprintf(tmp,512,"%s/c%06ld.tmp",od.c_str(),k);
    struct stat st; if(stat(fn,&st)==0) continue;
    u64 a=k*CH, b=a+CH, sub=CH/NSUB;
    primesieve::iterator it(a, b);
    u64 p=it.next_prime(); 
    u64 cnt=0, first=0, last=0;
    std::vector<u64> scnt(NSUB,0), ss2(NSUB,0); std::vector<u64> hist(HMAX,0);
    // per D: pre, suf (current run), full flag, prefix-max list of internal blocks
    u64 pre[ND], cur[ND], curstart[ND], bad[ND]; bool seenbad[ND];
    std::vector<std::pair<u64,u64>> rec[ND]; u64 best[ND];
    for(int d=0;d<ND;d++){pre[d]=0;cur[d]=0;curstart[d]=0;bad[d]=0;seenbad[d]=false;best[d]=0;}
    while(p<b){
      if(cnt==0){ first=p; for(int d=0;d<ND;d++){cur[d]=1;curstart[d]=p;} scnt[(p-a)/sub]++; }
      else{
        u64 g=p-last; int s=(p-a)/sub; scnt[s]++; ss2[s]+=g*g; hist[g<HMAX?g:HMAX-1]++;
        for(int d=0;d<ND;d++){
          if(g>(u64)Ds[d]) cur[d]++;
          else{ bad[d]++;
            if(!seenbad[d]){ pre[d]=cur[d]; seenbad[d]=true; }
            else if(cur[d]>best[d]){ best[d]=cur[d]; rec[d].push_back({curstart[d],cur[d]}); }
            cur[d]=1; curstart[d]=p; }
        }
      }
      last=p; cnt++; p=it.next_prime();
    }
    FILE*f=fopen(tmp,"w");
    fprintf(f,"K %ld %llu %llu %llu %llu %llu\n",k,(unsigned long long)a,(unsigned long long)b,(unsigned long long)cnt,(unsigned long long)first,(unsigned long long)last);
    for(int s=0;s<NSUB;s++) fprintf(f,"S %d %llu %llu\n",s,(unsigned long long)scnt[s],(unsigned long long)ss2[s]);
    for(int g=0;g<HMAX;g++) if(hist[g]) fprintf(f,"H %d %llu\n",g,(unsigned long long)hist[g]);
    for(int d=0;d<ND;d++){
      // F D seenbad pre suf sufstart bad nrec ; then R lines
      fprintf(f,"F %d %d %llu %llu %llu %llu %zu\n",Ds[d],(int)seenbad[d],(unsigned long long)pre[d],(unsigned long long)cur[d],(unsigned long long)curstart[d],(unsigned long long)bad[d],rec[d].size());
      for(auto&r:rec[d]) fprintf(f,"R %d %llu %llu\n",Ds[d],(unsigned long long)r.first,(unsigned long long)r.second);
    }
    fprintf(f,"E\n"); fclose(f); rename(tmp,fn);
  }
  return 0;
}
