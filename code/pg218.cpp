// pg218.cpp: Erdos #218 counts of rises/ties/falls of consecutive prime gaps, per chunk [k*CH,(k+1)*CH).
// Internal triples (p_n,p_{n+1},p_{n+2} all in chunk) are counted here; boundary triples in the combiner.
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <string>
#include <sys/stat.h>
typedef uint64_t u64;
static const int TMAX=2048;
int main(int argc,char**argv){
  u64 CH=strtoull(argv[1],0,10); long NC=atol(argv[2]); std::string od=argv[3]; mkdir(od.c_str(),0755);
  #pragma omp parallel for schedule(dynamic,1)
  for(long k=0;k<NC;k++){
    char fn[512],tmp[512]; snprintf(fn,512,"%s/t%06ld.txt",od.c_str(),k); snprintf(tmp,512,"%s/t%06ld.tmp",od.c_str(),k);
    struct stat st; if(stat(fn,&st)==0) continue;
    u64 a=k*CH,b=a+CH; primesieve::iterator it(a,b);
    u64 p=it.next_prime(); u64 q1=0,q2=0; u64 cnt=0,f1=0,f2=0; u64 G=0,E=0,L=0; u64 maxh=0,maxp=0; std::vector<u64> th(TMAX,0);
    while(p<b){
      if(cnt==0) f1=p; else if(cnt==1) f2=p;
      if(cnt>=2){ u64 d1=q1-q2, d2=p-q1; if(d2>d1)G++; else if(d2<d1)L++; else { E++; th[d1<TMAX?d1:TMAX-1]++; if(d1>maxh){maxh=d1;maxp=q2;} } }
      q2=q1; q1=p; cnt++; p=it.next_prime();
    }
    FILE*f=fopen(tmp,"w");
    fprintf(f,"K %ld %llu %llu %llu %llu %llu %llu %llu\n",k,(unsigned long long)a,(unsigned long long)b,(unsigned long long)cnt,(unsigned long long)f1,(unsigned long long)f2,(unsigned long long)q2,(unsigned long long)q1);
    fprintf(f,"C %llu %llu %llu %llu %llu\n",(unsigned long long)G,(unsigned long long)E,(unsigned long long)L,(unsigned long long)maxh,(unsigned long long)maxp);
    for(int h=0;h<TMAX;h++) if(th[h]) fprintf(f,"T %d %llu\n",h,(unsigned long long)th[h]);
    fprintf(f,"E\n"); fclose(f); rename(tmp,fn);
  }
  return 0;
}
