// Erdos #456 census, version without exceptions:
// pass 1: k_n with p_n = 1 + k_n n (deterministic Miller-Rabin), Pmax = max p_n.
// pass 2: segmented sieve of phi(m) for 1 <= m <= Pmax; minAll[t] = least m with phi(m)=t (t < Pmax).
// pass 3: m_n = min(p_n, min_{c: cn < p_n} minAll[cn])  (exact: m <= p_n and phi(m) < m for m > 1).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef unsigned __int128 u128;
static uint64_t mulmod(uint64_t a,uint64_t b,uint64_t m){return (u128)a*b%m;}
static uint64_t powmod(uint64_t a,uint64_t e,uint64_t m){uint64_t r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int isprime64(uint64_t n){ if(n<2)return 0; static const uint64_t sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%sp[i]==0) return n==sp[i]; }
  uint64_t d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){ uint64_t x=powmod(sp[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){x=mulmod(x,x,n); if(x==n-1){ok=1;break;}} if(!ok) return 0; }
  return 1; }
#define SEG (1u<<18)
int main(int argc,char**argv){
  uint64_t N=strtoull(argv[1],0,10); const char*outf=argc>2?argv[2]:0;
  uint16_t *K=malloc(2*(N+1)); uint64_t Pmax=0, nPmax=0;
  #pragma omp parallel for schedule(dynamic,4096) reduction(max:Pmax)
  for(uint64_t n=1;n<=N;n++){ uint64_t k=1; while(!isprime64(1+k*n)) k++; if(k>65535){fprintf(stderr,"k overflow\n");exit(1);} K[n]=k; if(1+k*n>Pmax) Pmax=1+k*n; }
  for(uint64_t n=1;n<=N;n++) if(1+(uint64_t)K[n]*n==Pmax){nPmax=n;break;}
  fprintf(stderr,"Pmax=%llu at n=%llu\n",(unsigned long long)Pmax,(unsigned long long)nPmax);
  if(Pmax>0xfffffff0ULL){fprintf(stderr,"too big for uint32\n");return 1;}
  uint32_t *minAll=malloc(4*(Pmax+1)); memset(minAll,0xff,4*(Pmax+1));
  uint64_t r=(uint64_t)sqrt((double)Pmax)+2; char*cp=calloc(r+1,1); uint32_t*P=malloc(4*r); int np=0;
  for(uint64_t i=2;i<=r;i++) if(!cp[i]){P[np++]=i; for(uint64_t j=i*i;j<=r;j+=i) cp[j]=1;}
  minAll[1]=1; // phi(1)=phi(2)=1, least is 1
  uint64_t nseg=(Pmax+SEG)/SEG;
  #pragma omp parallel
  { uint64_t *ph=malloc(8*SEG), *rem=malloc(8*SEG);
    #pragma omp for schedule(dynamic,1)
    for(uint64_t sg=0;sg<nseg;sg++){
      uint64_t s=sg*SEG, e=s+SEG-1; if(s<2) s=2; if(e>Pmax) e=Pmax; if(s>e) continue; uint64_t len=e-s+1;
      for(uint64_t i=0;i<len;i++){ph[i]=s+i; rem[i]=s+i;}
      for(int j=0;j<np;j++){ uint64_t p=P[j]; if(p*p>e) break; uint64_t st=(s+p-1)/p*p;
        for(uint64_t m=st;m<=e;m+=p){ uint64_t i=m-s; ph[i]=ph[i]/p*(p-1); do rem[i]/=p; while(rem[i]%p==0); } }
      for(uint64_t i=0;i<len;i++){ if(rem[i]>1) ph[i]=ph[i]/rem[i]*(rem[i]-1);
        uint32_t t=(uint32_t)ph[i], m=(uint32_t)(s+i); uint32_t old=__atomic_load_n(&minAll[t],__ATOMIC_RELAXED);
        while(m<old && !__atomic_compare_exchange_n(&minAll[t],&old,m,0,__ATOMIC_RELAXED,__ATOMIC_RELAXED)); }
    }
    free(ph); free(rem); }
  FILE*fo= outf? fopen(outf,"w"):0;
  uint8_t *occ=calloc(N+2,1); uint32_t *occn=calloc(N+2,4);
  uint64_t cntLess=0, dec=10; double sumratio=0;
  for(uint64_t n=1;n<=N;n++){
    uint64_t q=1+(uint64_t)K[n]*n, best=q;
    for(uint64_t c=1;c*n<q;c++){ uint32_t m=minAll[c*n]; if(m<best) best=m; }
    if(best<q) cntLess++; else if(q<=N+1){ if(occ[q]<255) occ[q]++; occn[q]=n; }
    if(fo) fprintf(fo,"%llu %llu %llu\n",(unsigned long long)n,(unsigned long long)best,(unsigned long long)q);
    if(n==dec||n==N){ printf("N=%llu  #{m_n<p_n}=%llu  #{m_n=p_n}=%llu  frac_less=%.6f\n",(unsigned long long)n,(unsigned long long)cntLess,(unsigned long long)(n-cntLess),(double)cntLess/n); if(n==dec) dec*=10; }
  }
  printf("Pmax=%llu at n=%llu (k=%u)\n",(unsigned long long)Pmax,(unsigned long long)nPmax,K[nPmax]);
  uint64_t once=0,onceTop=0; FILE*fp=fopen("once_primes.txt","w");
  for(uint64_t p=2;p<=N+1;p++) if(occ[p]==1){once++; if(occn[p]==p-1) onceTop++; fprintf(fp,"%llu %u\n",(unsigned long long)p,occn[p]);}
  fclose(fp);
  printf("primes p<=%llu that are m_n for exactly one n: %llu (single n = p-1 in %llu cases)\n",(unsigned long long)(N+1),(unsigned long long)once,(unsigned long long)onceTop);
  if(fo) fclose(fo); return 0;
}
