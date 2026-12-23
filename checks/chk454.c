// Independent checker for Erdős #454 prefix records of M_n = min_{0<i<n}(p_{n+i}+p_{n-i}) - 2p_n, 2<=n<=N.
// Different data structure from rec454b: primes >= 7 in a mod-30 wheel BITSET (8 bits / 30 integers), rank index for p_n,
// outward walks by bit scanning (ctz/clz) on 64-bit words. Reads the claimed record list (lines "record n=.. p_n=.. M_n=..").
// Verifies: (a) each claimed record n has exactly the claimed p_n and M_n (full scan over all 1<=i<n), and M_n > previous record;
// (b) every other n in [3,N] has some i with p_{n+i}+p_{n-i}-2p_n <= current claimed record value (so it is not a record).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef uint64_t u64; typedef int64_t i64;
static const int W[8]={1,7,11,13,17,19,23,29};
static int RI[30];
static u64 *bits; static u64 nwords; static u64 *rk; // rk[b] = number of set bits in words [0, b*64)
#define RB 64
static inline u64 val(u64 pos){ return 30*(pos>>3)+W[pos&7]; }
static u64 nextpos(u64 pos){ // smallest set bit position > pos
  u64 w=(pos+1)>>6; u64 m= ((pos+1)&63)? bits[w] & (~0ULL<<((pos+1)&63)) : bits[w]; while(!m){ w++; if(w>=nwords) return ~0ULL; m=bits[w]; } return (w<<6)+__builtin_ctzll(m); }
static u64 prevpos(u64 pos){ // largest set bit position < pos
  if(pos==0) return ~0ULL; u64 w=(pos-1)>>6; int sh=(pos-1)&63; u64 m= sh==63? bits[w] : bits[w] & ((2ULL<<sh)-1); while(!m){ if(w==0) return ~0ULL; w--; m=bits[w]; } return (w<<6)+63-__builtin_clzll(m); }
static u64 npr; // number of primes >=7 in bitset
static u64 pos_of_index(u64 k){ // k-th prime >=7 (k from 1)
  u64 lo=0, hi=nwords/RB; while(lo<hi){ u64 mid=(lo+hi+1)/2; if(rk[mid]<k) lo=mid; else hi=mid-1; } u64 c=rk[lo]; u64 w=lo*RB; while(1){ int pc=__builtin_popcountll(bits[w]); if(c+pc>=k) break; c+=pc; w++; }
  u64 m=bits[w]; for(u64 r=k-c; r>1; r--) m&=m-1; return (w<<6)+__builtin_ctzll(m); }
// prime by global index n (p_1=2,p_2=3,p_3=5,p_4=7,...)
static const u64 SMALL[4]={0,2,3,5};
typedef struct{ u64 pos; int idx; } it; // iterator: idx>0 small prime index if pos==~0
static u64 P(u64 n){ if(n<=3) return SMALL[n]; return val(pos_of_index(n-3)); }
// iterate downward: from global index j to j-1
typedef struct{ u64 n; u64 pos; } cur;
static u64 cur_val(cur*c){ return c->n<=3 ? SMALL[c->n] : val(c->pos); }
static void cur_up(cur*c){ if(c->n<3){ c->n++; return; } if(c->n==3){ c->n=4; c->pos=nextpos(~0ULL); return; } c->pos=nextpos(c->pos); c->n++; }
static void cur_down(cur*c){ if(c->n<=4){ c->n--; return; } c->pos=prevpos(c->pos); c->n--; }
static cur cur_at(u64 n){ cur c; c.n=n; c.pos= n>=4? pos_of_index(n-3):0; return c; }
static u64 nextpos_fromstart(void){ return 0; }
// records
static u64 *rn; static i64 *rM; static u64 *rp; static int nrec;
typedef struct{ u64 a,b; long bad; u64 maxw; } job;
static void* run(void*vp){ job*J=vp; // records index r with rn[r] <= n
  int r=0; while(r+1<nrec && rn[r+1]<J->a) r++; // rn[r] < a
  cur c=cur_at(J->a);
  for(u64 n=J->a;n<J->b;n++){ if(n>J->a) cur_up(&c);
    while(r+1<nrec && rn[r+1]<n) r++;
    int isrec = (r+1<nrec && rn[r+1]==n);
    i64 H=rM[r]; u64 pn=cur_val(&c);
    cur U=c, D=c; i64 best=INT64_MAX; u64 i;
    for(i=1;i<n;i++){ cur_up(&U); cur_down(&D); i64 S=(i64)(cur_val(&U)-pn)-(i64)(pn-cur_val(&D)); if(S<best) best=S; if(!isrec && S<=H){ if(i>J->maxw) J->maxw=i; break; } }
    if(isrec){ if(best!=rM[r+1] || pn!=rp[r+1] || best<=H){ fprintf(stderr,"RECORD MISMATCH n=%llu claimed M=%lld p=%llu got M=%lld p=%llu\n",(unsigned long long)n,(long long)rM[r+1],(unsigned long long)rp[r+1],(long long)best,(unsigned long long)pn); J->bad++; } }
    else if(i>=n){ fprintf(stderr,"UNCLAIMED RECORD n=%llu\n",(unsigned long long)n); J->bad++; } }
  return 0; }
int main(int argc,char**argv){ u64 N=strtoull(argv[1],0,10); int T=atoi(argv[2]); int CH=atoi(argv[3]); FILE*f=fopen(argv[4],"r");
  for(int t=0;t<8;t++) RI[W[t]]=t+1;
  rn=malloc(8*1000); rM=malloc(8*1000); rp=malloc(8*1000); nrec=0; char line[512];
  while(fgets(line,sizeof line,f)){ unsigned long long a,p; long long m; if(sscanf(line,"record n=%llu p_n=%llu M_n=%lld",&a,&p,&m)==3){ if(a>N) break; rn[nrec]=a; rp[nrec]=p; rM[nrec]=m; nrec++; } }
  if(nrec==0||rn[0]!=2){ fprintf(stderr,"bad record file\n"); return 1; }
  for(int r=1;r<nrec;r++) if(rn[r]<=rn[r-1]){ fprintf(stderr,"records not strictly increasing in n\n"); return 1; }
  // sieve limit: need p_{2N} ; use generous estimate, verify count afterwards
  double ln=log(2.0*N); u64 LIM=(u64)(2.0*N*(ln+log(ln)-0.9))+100000000ULL; u64 nbytes=LIM/30+1; nwords=(nbytes+7)/8+1; nwords=(nwords+RB-1)/RB*RB;
  bits=calloc(nwords,8); uint8_t*B=(uint8_t*)bits;
  u64 sq=(u64)sqrt((double)(30.0*nbytes))+2; char*sm=calloc(sq+1,1); u64*bp=malloc(8*sq); long nb=0; for(u64 i=2;i<=sq;i++) if(!sm[i]){ bp[nb++]=i; for(u64 j=i*i;j<=sq;j+=i) sm[j]=1; }
  // segmented wheel sieve, threads over byte segments
  const u64 SB=1<<22; u64 nseg=(nbytes+SB-1)/SB;
  void* sv(void*vp){ long t=(long)vp; for(u64 sgi=t; sgi<nseg; sgi+=T){ u64 b0=sgi*SB, b1=b0+SB; if(b1>nbytes) b1=nbytes; memset(B+b0,0xFF,b1-b0); u64 L=30*b0, R=30*b1;
      for(long i=3;i<nb;i++){ u64 p=bp[i]; if(p*p>=R) break; for(int t2=0;t2<8;t2++){ u64 w=W[t2]; // j ≡ w mod 30, j>=p, p*j>=L
          u64 jmin = (L+p-1)/p; if(jmin<p) jmin=p; /* first j with p*j >= L: never write into another thread's segment */ u64 j=jmin - (jmin%30) + w; if(j<jmin) j+=30; u64 m=p*j; u64 step=30*p; int bit=RI[m%30]-1;
          for(; m<R; m+=step) B[m/30-b0+b0] &= (uint8_t)~(1u<<bit); } } }
    return 0; }
  pthread_t th[64]; for(long t=0;t<T;t++) pthread_create(&th[t],0,sv,(void*)t); for(int t=0;t<T;t++) pthread_join(th[t],0);
  B[0]&=~1u; // 1 is not prime
  for(u64 k=nbytes; k<nwords*8; k++) B[k]=0;
  rk=malloc(8*(nwords/RB+2)); u64 c=0; for(u64 b=0;b<nwords/RB;b++){ rk[b]=c; for(int k=0;k<RB;k++) c+=__builtin_popcountll(bits[b*RB+k]); } rk[nwords/RB]=c; npr=c;
  if(npr+3 < 2*N){ fprintf(stderr,"not enough primes %llu\n",(unsigned long long)(npr+3)); return 1; }
  u64 pl=P(2*N-1); printf("wheel bitset: %llu primes up to %llu; p_%llu=%llu; p_1e6=%llu\n",(unsigned long long)(npr+3),(unsigned long long)(30*nbytes),(unsigned long long)(2*N-1),(unsigned long long)pl,(unsigned long long)P(1000000)); fflush(stdout);
  job*J=calloc(CH,sizeof(job)); for(int i=0;i<CH;i++){ J[i].a=3+(N-2)*(u64)i/CH; J[i].b=3+(N-2)*(u64)(i+1)/CH; }
  long next=0; pthread_mutex_t mu=PTHREAD_MUTEX_INITIALIZER;
  void* wk(void*vp){ while(1){ pthread_mutex_lock(&mu); long k=next++; pthread_mutex_unlock(&mu); if(k>=CH) break; run(&J[k]); fprintf(stderr,"chunk %ld/%d done\n",k,CH); } return 0; }
  for(long t=0;t<T;t++) pthread_create(&th[t],0,wk,0); for(int t=0;t<T;t++) pthread_join(th[t],0);
  long bad=0; u64 mw=0; for(int i=0;i<CH;i++){ bad+=J[i].bad; if(J[i].maxw>mw) mw=J[i].maxw; }
  // n=2 record check
  if(rM[0]!=(i64)(P(3)-P(2))-(i64)(P(2)-P(1))) bad++;
  printf("%s: N=%llu, %d claimed records (last n=%llu M=%lld), max non-record witness radius %llu, failures %ld\n", bad?"FAILED":"VERIFIED",(unsigned long long)N,nrec,(unsigned long long)rn[nrec-1],(long long)rM[nrec-1],(unsigned long long)mw,bad);
  return bad?1:0; }
