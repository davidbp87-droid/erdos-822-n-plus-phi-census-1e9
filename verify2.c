// Independent adversarial checks for census822 (different methods):
//  trial X   : per-n trial division by primes, bitmaps, counts and
//              longest missing runs for X (use X=10^7)
//  sums M    : summatory checks for sum_{n<=M} f(n), f=phi,sigma,tau,omega
//              phi: Du Jiao sieve; sigma/tau: divisor summatory grouping;
//              omega: segmented prime sieve, sum_p floor(M/p).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static void die(const char *m){fprintf(stderr,"error: %s\n",m);exit(1);}
static void print_u128(u128 x){char buf[64];int i=63;buf[i]=0;if(!x)buf[--i]='0';while(x){buf[--i]='0'+(int)(x%10);x/=10;}printf("%s",buf+i);}

static int *primes; static int np;
static void sieve_primes(uint32_t lim){
    uint8_t *comp=calloc(lim+1,1); primes=malloc((lim+1)*sizeof(int)); np=0;
    for(uint32_t i=2;i<=lim;i++) if(!comp[i]){primes[np++]=(int)i;
        if((uint64_t)i*i<=lim) for(uint32_t j=i*i;j<=lim;j+=i) comp[j]=1;}
    free(comp);
}

static int trial(uint64_t X){
    uint32_t lim=1; while((uint64_t)(lim+1)*(lim+1)<=X) lim++;
    sieve_primes(lim);
    uint64_t nb=(X+8)/8; uint8_t *bits[4];
    for(int f=0;f<4;f++){bits[f]=calloc(nb,1); if(!bits[f])die("alloc");}
    uint64_t sums[4]={0,0,0,0};
    for(uint64_t n=1;n<X;n++){
        uint64_t r=n, phi=n, sigma=1, tau=1, omega=0;
        for(int i=0;i<np && (uint64_t)primes[i]*primes[i]<=r;i++){
            uint64_t p=primes[i]; if(r%p) continue;
            int e=0; uint64_t pw=1, fac=1;
            while(r%p==0){r/=p;pw*=p;fac+=pw;e++;}
            phi-=phi/p; sigma*=fac; tau*=(e+1); omega++;
        }
        if(r>1){phi-=phi/r; sigma*=r+1; tau*=2; omega++;}
        if(n==1){phi=1;sigma=1;tau=1;omega=0;}
        uint64_t v[4]={n+phi,n+sigma,n+tau,n+omega};
        uint64_t fv[4]={phi,sigma,tau,omega};
        for(int f=0;f<4;f++){sums[f]+=fv[f];
            if(v[f]<=X) bits[f][v[f]>>3]|=(uint8_t)(1u<<(v[f]&7));}
    }
    const char *names[4]={"phi","sigma","tau","omega"};
    for(int f=0;f<4;f++){
        uint64_t cnt=0,run=0,best=0,best_end=0;
        for(uint64_t v=1;v<=X;v++){
            if(bits[f][v>>3]&(1u<<(v&7))){cnt++;run=0;}
            else{run++; if(run>best){best=run;best_end=v;}}
        }
        uint64_t h=1469598103934665603ULL;
        for(uint64_t i=0;i<nb;i++){h^=bits[f][i];h*=1099511628211ULL;}
        printf("%s X=%llu count=%llu longest_missing=%llu ending=%llu bitmap_fnv1a=%016llx sum_f=%llu\n",
            names[f],(unsigned long long)X,(unsigned long long)cnt,
            (unsigned long long)best,(unsigned long long)best_end,
            (unsigned long long)h,(unsigned long long)sums[f]);
    }
    return 0;
}

// summatory totient via Du Jiao
static uint64_t *phi_prefix; static uint32_t phi_lim;
static uint64_t *memo_key; static u128 *memo_val; static int memo_n;
static u128 S_phi(uint64_t n){
    if(n<=phi_lim) return phi_prefix[n];
    for(int i=0;i<memo_n;i++) if(memo_key[i]==n) return memo_val[i];
    u128 res=(u128)n*(n+1)/2;
    uint64_t l=2;
    while(l<=n){uint64_t q=n/l; uint64_t r=n/q; res-=(u128)(r-l+1)*S_phi(q); l=r+1;}
    memo_key[memo_n]=n; memo_val[memo_n]=res; memo_n++;
    return res;
}
static u128 sum_phi(uint64_t M){
    phi_lim=2000000; if(M<phi_lim) phi_lim=(uint32_t)M;
    uint32_t *phi=malloc((phi_lim+1)*sizeof(uint32_t));
    uint8_t *comp=calloc(phi_lim+1,1);
    int *pr=malloc((phi_lim+1)*sizeof(int)); int npr=0;
    phi[0]=0; if(phi_lim>=1)phi[1]=1;
    for(uint32_t i=2;i<=phi_lim;i++){
        if(!comp[i]){pr[npr++]=(int)i;phi[i]=i-1;}
        for(int j=0;j<npr && (uint64_t)i*pr[j]<=phi_lim;j++){
            comp[i*pr[j]]=1;
            if(i%pr[j]==0){phi[i*pr[j]]=phi[i]*pr[j];break;}
            phi[i*pr[j]]=phi[i]*(pr[j]-1);
        }
    }
    phi_prefix=malloc((phi_lim+1)*sizeof(uint64_t)); phi_prefix[0]=0;
    for(uint32_t i=1;i<=phi_lim;i++) phi_prefix[i]=phi_prefix[i-1]+phi[i];
    memo_key=malloc(100000*sizeof(uint64_t)); memo_val=malloc(100000*sizeof(u128)); memo_n=0;
    return S_phi(M);
}
static u128 sum_tau(uint64_t M){ // sum floor(M/d), grouped
    u128 res=0; uint64_t l=1;
    while(l<=M){uint64_t q=M/l; uint64_t r=M/q; res+=(u128)q*(r-l+1); l=r+1;}
    return res;
}
static u128 sum_sigma(uint64_t M){ // sum d*floor(M/d), grouped
    u128 res=0; uint64_t l=1;
    while(l<=M){uint64_t q=M/l; uint64_t r=M/q;
        res+=(u128)q*((u128)(l+r)*(r-l+1)/2); l=r+1;}
    return res;
}
static u128 sum_omega(uint64_t M){ // sum over primes p<=M of floor(M/p), segmented sieve
    uint32_t lim=1; while((uint64_t)(lim+1)*(lim+1)<=M) lim++;
    sieve_primes(lim);
    u128 res=0;
    const uint64_t B=1<<20;
    uint8_t *comp=malloc(B);
    for(uint64_t lo=2;lo<=M;lo+=B){
        uint64_t hi=lo+B-1; if(hi>M)hi=M;
        memset(comp,0,hi-lo+1);
        for(int i=0;i<np;i++){uint64_t p=primes[i];
            uint64_t start=(lo+p-1)/p*p; if(start<p*p)start=p*p;
            for(uint64_t x=start;x<=hi;x+=p) comp[x-lo]=1;}
        for(uint64_t x=lo;x<=hi;x++) if(!comp[x-lo]) res+=M/x;
    }
    return res;
}
static int sums(uint64_t M){
    printf("sum_phi(%llu)=", (unsigned long long)M); print_u128(sum_phi(M)); printf("\n");
    printf("sum_sigma(%llu)=", (unsigned long long)M); print_u128(sum_sigma(M)); printf("\n");
    printf("sum_tau(%llu)=", (unsigned long long)M); print_u128(sum_tau(M)); printf("\n");
    printf("sum_omega(%llu)=", (unsigned long long)M); print_u128(sum_omega(M)); printf("\n");
    return 0;
}
int main(int argc,char**argv){
    if(argc<3) die("usage: verify2 trial X | sums M");
    uint64_t a=strtoull(argv[2],NULL,10);
    if(!strcmp(argv[1],"trial")) return trial(a);
    if(!strcmp(argv[1],"sums")) return sums(a);
    die("bad mode"); return 1;
}
