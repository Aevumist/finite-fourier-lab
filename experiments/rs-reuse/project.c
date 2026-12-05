#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define P UINT32_C(2130706433)
#define G UINT32_C(0x6ac49f88)
#define E 5

typedef uint32_t F;
static F add(F x,F y){ F z=x+y; return z>=P?z-P:z; }
static F sub(F x,F y){ return x>=y?x-y:x+P-y; }
static F mul(F x,F y){ return (F)((uint64_t)x*y%P); }
static F power(F x,uint32_t n){ F y=1; for(;n;n>>=1,x=mul(x,x))if(n&1)y=mul(y,x); return y; }
static F root(unsigned k){assert(k<=24);return power(G,1u<<(24-k));}
static uint64_t state;
static F rnd(void){state^=state<<13;state^=state>>7;state^=state<<17;return (F)(state%P);}
static void *alloc(size_t n,size_t s){assert(n<=SIZE_MAX/s);void *p=calloc(n,s);assert(p);return p;}
static double now(void){struct timespec t; assert(!clock_gettime(CLOCK_MONOTONIC,&t));return t.tv_sec+t.tv_nsec*1e-9;}
static size_t reverse(size_t x,unsigned k){size_t y=0;for(unsigned i=0;i<k;i++,x>>=1)y=2*y+(x&1);return y;}

// Compact row-major radix-2 transform; all twiddles and coset powers common.
static void fft(F *a,size_t d,size_t w,const F *tw){
    for(size_t len=2;len<=d;len*=2){size_t h=len/2,step=d/len;
        for(size_t base=0;base<d;base+=len){
            for(size_t j=0;j<h;j++){
                F *x=a+(base+j)*w,*y=x+h*w;
                if(j==0)for(size_t k=0;k<w;k++){F u=x[k],v=y[k];x[k]=add(u,v);y[k]=sub(u,v);}
                else {F z=tw[j*step];for(size_t k=0;k<w;k++){F u=x[k],v=mul(y[k],z);x[k]=add(u,v);y[k]=sub(u,v);}}
            }
        }
    }
}

static void encode(const F *in,F *out,F *tmp,size_t d,size_t c,unsigned rank,
                   const size_t *rev,const F *tw,const F *phase,const F basis[E][E],int method){
    size_t w=c*E,s=c*rank;
    if(!method){
        for(size_t i=0;i<d;i++){
            const F *src=in+i*w;F *dst=out+rev[i]*w;
            if(phase[i]==1)memcpy(dst,src,w*sizeof(F));
            else for(size_t j=0;j<w;j++)dst[j]=mul(src[j],phase[i]);
        }
        fft(out,d,w,tw);return;
    }
    assert(rank>0&&rank<E);
    for(size_t i=0;i<d;i++){
        const F *src=in+i*w;F *dst=tmp+rev[i]*s;
        for(size_t v=0;v<c;v++)for(unsigned j=0;j<rank;j++){
            F x=src[v*E+j];dst[v*rank+j]=phase[i]==1?x:mul(x,phase[i]);
        }
    }
    fft(tmp,d,s,tw);
    for(size_t i=0;i<d;i++)for(size_t v=0;v<c;v++){
        const F *src=tmp+i*s+v*rank;F *dst=out+i*w+v*E;
        for(unsigned j=0;j<rank;j++)dst[j]=src[j];
        for(unsigned j=rank;j<E;j++){
            F x=mul(src[0],basis[0][j]);
            for(unsigned k=1;k<rank;k++)x=add(x,mul(src[k],basis[k][j]));
            dst[j]=x;
        }
    }
}

static void oracle(const F *in,const F *out,size_t d,size_t w,F g,F shift){
    // Independent direct evaluation, all rows at small d, fixed 7 otherwise.
    size_t samples=d<=32?d:7;
    for(size_t i=0;i<samples;i++){
        size_t idx=d<=32?i:(i*(d-1))/(samples-1);
        F x=mul(shift,power(g,(uint32_t)idx));
        for(size_t k=0;k<w;k++){F h=0;for(size_t j=d;j--;)h=add(mul(h,x),in[j*w+k]);assert(h==out[idx*w+k]);}
    }
}

int main(int argc,char **argv){
    if(argc!=7){fprintf(stderr,"usage: project log_degree log_width log_rate rank repetitions seed\n");return 2;}
    unsigned k=(unsigned)strtoul(argv[1],0,10), b=(unsigned)strtoul(argv[2],0,10),
             r=(unsigned)strtoul(argv[3],0,10), rank=(unsigned)strtoul(argv[4],0,10),
             reps=(unsigned)strtoul(argv[5],0,10);
    uint64_t seed=strtoull(argv[6],0,10);state=seed;
    assert(seed&&k>=1&&k<=18&&b<=7&&r>=1&&k+r<=24&&rank>=1&&rank<E);
    size_t d=(size_t)1<<k,c=(size_t)1<<b,R=(size_t)1<<r,w=c*E,n=d*w;
    F *in=alloc(n,sizeof(F)),*a=alloc(n,sizeof(F)),*z=alloc(n,sizeof(F)),*tmp=alloc(d*c*rank,sizeof(F));
    F *tw=alloc(d/2,sizeof(F)),*phase=alloc(d,sizeof(F));size_t *rev=alloc(d,sizeof(size_t));
    F basis[E][E]={{0}};for(unsigned i=0;i<rank;i++)for(unsigned j=rank;j<E;j++)basis[i][j]=rnd();
    for(size_t i=0;i<d*c;i++){
        F *p=in+i*E;for(unsigned j=0;j<rank;j++)p[j]=rnd();
        for(unsigned j=rank;j<E;j++)for(unsigned h=0;h<rank;h++)p[j]=add(p[j],mul(p[h],basis[h][j]));
    }
    F g=root(k);tw[0]=1;for(size_t i=1;i<d/2;i++)tw[i]=mul(tw[i-1],g);
    for(size_t i=0;i<d;i++)rev[i]=reverse(i,k);
    F big=root(k+r);assert(power(big,(uint32_t)R)==g);
    size_t cosets[3]={0,1,R-1},nc=R==2?2:3;
    for(size_t ci=0;ci<nc;ci++){
        F shift=power(big,(uint32_t)cosets[ci]);phase[0]=1;
        for(size_t i=1;i<d;i++)phase[i]=mul(phase[i-1],shift);
        encode(in,a,tmp,d,c,rank,rev,tw,phase,basis,0);
        encode(in,z,tmp,d,c,rank,rev,tw,phase,basis,1);
        assert(!memcmp(a,z,n*sizeof(F)));oracle(in,a,d,w,g,shift);
        // Rotating A/A/B order; all output reconstruction/copies timed.
        for(unsigned t=0;t<reps;t++){
            double ms[3];
            for(unsigned j=0;j<3;j++){
                unsigned id=(t+j)%3;double start=now();
                encode(in,z,tmp,d,c,rank,rev,tw,phase,basis,id==2);
                ms[id]=(now()-start)*1000;
                assert(!memcmp(a,z,n*sizeof(F)));
            }
            printf("{\"log_degree\":%u,\"log_width\":%u,\"log_rate\":%u,\"rank\":%u,\"seed\":%" PRIu64 ",\"coset\":%zu,\"repeat\":%u,\"a_ms\":%.6f,\"aa_ms\":%.6f,\"b_ms\":%.6f}\n",k,b,r,rank,seed,cosets[ci],t,ms[0],ms[1],ms[2]);
        }
    }
    free(in);free(a);free(z);free(tmp);free(tw);free(phase);free(rev);return 0;
}
