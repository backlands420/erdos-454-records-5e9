// Erdős #454: M_n = min_{0<i<n} (p_{n+i} + p_{n-i}) - 2 p_n  (OEIS A389677). Exact strict prefix records for 2 <= n <= N.
// Storage: b[j] = g_j/2 for j>=2 (g_j = p_{j+1}-p_j, even), b[1]=0 and g_1=1 handled explicitly. 1 byte per prime.
// S_n(i) = sum_{j=n}^{n+i-1} g_j - sum_{j=n-i}^{n-1} g_j.  n is not a new record iff exists i with S_n(i) <= H (current record).
// Records are rechecked serially and get a full scan over 1<=i<n (exact M_n). Parallel sieve (odd-only bytes) with ordered merge.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128;
static uint8_t *b; static u64 NP=0, cap; static u64 *cp; // cp[k] = p_{1+k*2^16}
static inline i64 G(u64 j){ return j==1 ? 1 : 2*(i64)b[j]; }
static u64 pr_at(u64 n){ u64 k=(n-1)>>16; u64 p=cp[k]; for(u64 j=1+(k<<16); j<n; j++) p+=G(j); return p; }
static int nonrecord(u64 n, i64 H, u64 *w){ i64 R=0,L=0; for(u64 i=1;i<n;i++){ R+=b[n+i-1]; L+=b[n-i]; i64 S=2*(R-L) - (n-i==1); if(S<=H){*w=i;return 1;} } return 0; }
static i64 fullmin(u64 n, u64 *arg){ i64 R=0,L=0,best=INT64_MAX; for(u64 i=1;i<n;i++){ R+=b[n+i-1]; L+=b[n-i]; i64 S=2*(R-L)-(n-i==1); if(S<best){best=S;*arg=i;} } return best; }
// ---- parallel sieve
static u64 *bp; static long nb; static const u64 SEG=1ULL<<25; // odd numbers per segment -> covers 2*SEG integers
typedef struct{ u64 L; uint32_t *off; long cnt; uint8_t *s; } sjob;
static void* sieve_seg(void*vp){ sjob*J=vp; u64 L=J->L, R=L+2*SEG; memset(J->s,1,SEG); // s[k] <-> L+2k+1 (L even)
  for(long i=1;i<nb;i++){ u64 p=bp[i]; if(p*p>=R) break; u64 st=p*p; if(st<L+1){ st=(L+1+p-1)/p*p; if(!(st&1)) st+=p; } for(u64 m=st;m<R;m+=2*p) J->s[(m-L-1)>>1]=0; }
  if(L==0) J->s[0]=0; // 1
  long c=0; for(u64 k=0;k<SEG;k++) if(J->s[k]) J->off[c++]=(uint32_t)k; J->cnt=c; return 0; }
int main(int argc,char**argv){ u64 N=strtoull(argv[1],0,10); int T=atoi(argv[2]); u64 BLK=strtoull(argv[3],0,10);
  double ln=log(2.0*N), est=2.0*N*(ln+log(ln)-0.9)+1e7; u64 LIM=(u64)est;
  u64 sq=(u64)sqrt((double)LIM)+2; char*sm=calloc(sq+1,1); bp=malloc(8*sq); nb=0; for(u64 i=2;i<=sq;i++) if(!sm[i]){bp[nb++]=i; for(u64 j=i*i;j<=sq;j+=i)sm[j]=1;}
  cap=2*N+10; b=malloc(cap+2); cp=malloc(8*((cap>>16)+3)); u64 last=0; u128 psum=0; u64 fnv=1469598103934665603ULL; int maxgap=0;
  // p_1=2
  NP=1; cp[0]=2; last=2; psum=2;
  sjob J[64]; pthread_t th[64]; for(int t=0;t<T;t++){ J[t].off=malloc(4*SEG); J[t].s=malloc(SEG); }
  int done=0; for(u64 L=0; !done && L<LIM; L+=2*SEG*T){
    for(int t=0;t<T;t++){ J[t].L=L+2*SEG*t; pthread_create(&th[t],0,sieve_seg,&J[t]); }
    for(int t=0;t<T;t++) pthread_join(th[t],0);
    for(int t=0;t<T && !done;t++) for(long c=0;c<J[t].cnt;c++){ u64 m=J[t].L+2*(u64)J[t].off[c]+1; u64 gap=m-last; NP++;
        if(NP==2){ b[1]=0; } else { if(gap>510||(gap&1)){fprintf(stderr,"bad gap %llu at %llu\n",(unsigned long long)gap,(unsigned long long)m);return 1;} b[NP-1]=(uint8_t)(gap/2); }
        if((int)gap>maxgap) maxgap=(int)gap; if(((NP-1)&65535)==0) cp[(NP-1)>>16]=m; last=m; psum+=m; fnv=(fnv^m)*1099511628211ULL; if(NP>=2*N){done=1;break;} } }
  if(NP<2*N){ fprintf(stderr,"not enough primes: %llu\n",(unsigned long long)NP); return 1; }
  { char buf[64]; int k=63; buf[k]=0; u128 x=psum; do{ buf[--k]='0'+(int)(x%10); x/=10; }while(x);
    printf("primes p_1..p_%llu stored; p_%llu=%llu; sum of these primes=%s; fnv64(p_2..p_last)=%016llx; max gap %d\n",(unsigned long long)NP,(unsigned long long)NP,(unsigned long long)last,buf+k,(unsigned long long)fnv,maxgap); } fflush(stdout);
  i64 H=G(2)-G(1); u64 Hn=2; printf("record n=2 p_n=3 M_n=%lld argmin_i=1\n",(long long)H);
  u64 maxw=1; long ncand=0;
  typedef struct{u64 a,b; i64 H; u64 *cand; long nc,cap; u64 maxw;} rj;
  for(u64 a=3, bl; a<=N; a+=bl){ bl = a/64 < BLK ? (a/64 > 1000 ? a/64 : 1000) : BLK; u64 e=a+bl; if(e>N+1) e=N+1; rj R[64]; memset(R,0,sizeof R);
    for(int t=0;t<T;t++){ R[t].a=a+(e-a)*t/T; R[t].b=a+(e-a)*(t+1)/T; R[t].H=H; }
    void* runner(void*vp){ rj*Q=vp; for(u64 n=Q->a;n<Q->b;n++){ u64 w; if(nonrecord(n,Q->H,&w)){ if(w>Q->maxw)Q->maxw=w; } else { if(Q->nc==Q->cap){Q->cap=Q->cap?2*Q->cap:64; Q->cand=realloc(Q->cand,8*Q->cap);} Q->cand[Q->nc++]=n; } } return 0; }
    for(int t=0;t<T;t++) pthread_create(&th[t],0,runner,&R[t]); for(int t=0;t<T;t++) pthread_join(th[t],0);
    for(int t=0;t<T;t++){ if(R[t].maxw>maxw) maxw=R[t].maxw; for(long c=0;c<R[t].nc;c++){ u64 n=R[t].cand[c]; ncand++; u64 w;
        if(nonrecord(n,H,&w)){ if(w>maxw)maxw=w; continue; } u64 arg; i64 M=fullmin(n,&arg); if(M<=H){fprintf(stderr,"inconsistency\n");return 2;}
        H=M; Hn=n; printf("record n=%llu p_n=%llu M_n=%lld argmin_i=%llu\n",(unsigned long long)n,(unsigned long long)pr_at(n),(long long)M,(unsigned long long)arg); fflush(stdout);} free(R[t].cand); }
    if(((e-1)%1000000000ULL)<bl || e>N) { printf("checkpoint n<=%llu: max M=%lld first at n=%llu; max non-record witness radius %llu; candidates rechecked %ld\n",(unsigned long long)(e-1),(long long)H,(unsigned long long)Hn,(unsigned long long)maxw,ncand); fflush(stdout);} }
  printf("DONE N=%llu max_{2<=n<=N} M_n = %lld first at n=%llu p_n=%llu\n",(unsigned long long)N,(long long)H,(unsigned long long)Hn,(unsigned long long)pr_at(Hn)); return 0; }
