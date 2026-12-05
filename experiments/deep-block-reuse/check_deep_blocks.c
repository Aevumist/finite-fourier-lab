#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Public synthetic DEEP coefficient-path experiment. No transcript or prover.
 * Arithmetic in F_p[t]/(t^4+11), the pinned BabyBear extension. */
#define P UINT32_C(2013265921)
#define ROWS 20
#define GROUPS 2
#define MAX_ROOTS 3
#define TILE 1024
#define METHODS 5

typedef uint32_t F;
typedef struct { F x[4]; } E;
static const E ZERO={{0,0,0,0}}, ONE={{1,0,0,0}};
#ifdef COUNT_OPS
static uint64_t adds, muls;
#define ADD_COUNT (++adds)
#define MUL_COUNT (++muls)
#else
#define ADD_COUNT ((void)0)
#define MUL_COUNT ((void)0)
#endif
static inline F add(F a,F b){ADD_COUNT; F c=a+b; return c>=P?c-P:c;}
static inline F sub(F a,F b){ADD_COUNT; return a>=b?a-b:a+P-b;}
static inline F mul(F a,F b){MUL_COUNT; return (F)((uint64_t)a*b%P);}
static inline E ea(E a,E b){for(int i=0;i<4;i++)a.x[i]=add(a.x[i],b.x[i]);return a;}
static inline E es(E a,E b){for(int i=0;i<4;i++)a.x[i]=sub(a.x[i],b.x[i]);return a;}
static inline E scale(E a,F b){for(int i=0;i<4;i++)a.x[i]=mul(a.x[i],b);return a;}
static inline E em(E a,E b){
    F c[7]={0};
    /* Each of the seven diagonals has a first product, not a zero add. */
    for(int k=0;k<7;k++){
        int lo=k>3?k-3:0,hi=k<3?k:3;
        F s=mul(a.x[lo],b.x[k-lo]);
        for(int i=lo+1;i<=hi;i++)s=add(s,mul(a.x[i],b.x[k-i]));
        c[k]=s;
    }
    E y={{sub(c[0],mul(11,c[4])),sub(c[1],mul(11,c[5])),sub(c[2],mul(11,c[6])),c[3]}};
    return y;
}
static E epow(E x,__uint128_t a){E y=ONE;while(a){if(a&1)y=em(y,x);a>>=1;if(a)x=em(x,x);}return y;}
static int eq(E a,E b){return memcmp(&a,&b,sizeof(E))==0;}
static E inv(E x){assert(!eq(x,ZERO));__uint128_t pp=P;pp=pp*pp*pp*pp;E y=epow(x,pp-2);assert(eq(em(x,y),ONE));return y;}
static uint64_t rng=0;
static F rnd(void){rng=rng*UINT64_C(6364136223846793005)+1;return (F)((rng>>16)%P);}
static F fpow(F x,uint64_t a){F y=1;while(a){if(a&1)y=mul(y,x);a>>=1;if(a)x=mul(x,x);}return y;}
static E random_e(void){E x;for(int j=0;j<4;j++)x.x[j]=rnd();return x;}
static void *alloc(size_t n,size_t s){assert(n&&s&&n<=SIZE_MAX/s);void*p=malloc(n*s);assert(p);return p;}
static size_t bitrev(size_t i,size_t n){size_t j=0;for(;n>1;n>>=1){j=(j<<1)|(i&1);i>>=1;}return j;}
static double now(void){struct timespec ts;assert(clock_gettime(CLOCK_MONOTONIC,&ts)==0);return ts.tv_sec+ts.tv_nsec*1e-9;}
static const char *names[METHODS]={"whole-serial","blocked-serial","blocked-fresh","blocked-reuse","blocked-reuse-control"};

typedef struct {
    size_t n,b,nb;
    int d[GROUPS];
    int first[GROUPS+1];
    E z[GROUPS][MAX_ROOTS],delta[GROUPS][MAX_ROOTS][MAX_ROOTS],weight[ROWS];
    E mix;
    F *input;
    E *powers,*starts,*cache,*vals,*u,*numer,*carry;
    F *output;
    int *ok;
} Work;
static size_t pi(const Work*w,int g,int j,size_t i){return ((size_t)g*MAX_ROOTS+j)*w->n+i;}
static size_t si(const Work*w,int g,int j,size_t b){return ((size_t)g*MAX_ROOTS+j)*w->nb+b;}
static size_t ci(const Work*w,int r,int j,size_t b){return ((size_t)r*MAX_ROOTS+j)*w->nb+b;}
static int group(const Work*w,int r){return r<w->first[1]?0:1;}
static size_t end(const Work*w,size_t b){size_t e=(b+1)*w->b;return e<w->n?e:w->n;}
static void create(Work*w,size_t n,int d0,int d1,uint64_t seed,int mode){
    memset(w,0,sizeof(*w));assert(n>=1&&(n&(n-1))==0);assert(d0>=1&&d0<=MAX_ROOTS&&d1>=1&&d1<=MAX_ROOTS&&n>=(size_t)(d0>d1?d0:d1));
    w->n=n;w->b=n<TILE?n:TILE;w->nb=(n+w->b-1)/w->b;w->d[0]=d0;w->d[1]=d1;w->first[0]=0;w->first[1]=4;w->first[2]=ROWS;
    w->input=alloc(ROWS*n,sizeof(F));w->powers=alloc(GROUPS*MAX_ROOTS*n,sizeof(E));w->starts=alloc(GROUPS*MAX_ROOTS*w->nb,sizeof(E));w->cache=alloc(ROWS*MAX_ROOTS*w->nb,sizeof(E));w->vals=alloc(ROWS*MAX_ROOTS,sizeof(E));w->u=alloc(ROWS*MAX_ROOTS,sizeof(E));w->numer=alloc(GROUPS*n,sizeof(E));w->carry=alloc(GROUPS*MAX_ROOTS*w->nb,sizeof(E));w->output=alloc(4*n,sizeof(F));w->ok=alloc(GROUPS*w->nb,sizeof(int));
    rng=seed;for(size_t i=0;i<ROWS*n;i++)w->input[i]=mode==2?P-1:rnd();
    E z=mode==1?ZERO:random_e();w->mix=random_e();if(mode==3)w->mix=ZERO;
    /* Synthetic challenge points. For the one-root workload use z,z^4,
       matching the pinned multiplication-circuit tap structure. Multi-root
       fixtures also exercise exact distinct-point divided differences. */
    w->z[0][0]=z;w->z[1][0]=epow(z,4);
    for(int g=0;g<GROUPS;g++)for(int j=1;j<w->d[g];j++){
        E t=w->z[g][0];
        if(eq(t,ZERO))t.x[0]=(F)j;
        else {F w_inv=fpow(137,(UINT64_C(1)<<27)-((UINT64_C(1)<<27)/n)*(uint64_t)j);t=scale(t,w_inv);}
        w->z[g][j]=t;
    }
}
static void destroy(Work*w){free(w->input);free(w->powers);free(w->starts);free(w->cache);free(w->vals);free(w->u);free(w->numer);free(w->carry);free(w->output);free(w->ok);}

/* Both controls use exact shared powers. The blocked version only needs
   local powers and block weights. All setup is inside application timing. */
static void prepare(Work*w,int full){
    for(int g=0;g<GROUPS;g++)for(int j=0;j<w->d[g];j++){
        for(int k=j+1;k<w->d[g];k++)w->delta[g][j][k]=inv(es(w->z[g][k],w->z[g][j]));
        E z=w->z[g][j],jump=epow(z,w->b);E x=ONE;
        for(size_t b=0;b<w->nb;b++){w->starts[si(w,g,j,b)]=x;if(b+1<w->nb)x=em(x,jump);}
        if(!full){x=ONE;for(size_t i=0;i<w->b;i++){w->powers[pi(w,g,j,i)]=x;if(i+1<w->b)x=em(x,z);}}
    }
    if(full){
        #pragma omp parallel for schedule(static)
        for(size_t job=0;job<GROUPS*MAX_ROOTS*w->nb;job++){
            int g=(int)(job/(MAX_ROOTS*w->nb)),j=(int)((job/w->nb)%MAX_ROOTS);size_t b=job%w->nb;
            if(j>=w->d[g])continue;
            E x=w->starts[si(w,g,j,b)];size_t s=b*w->b,e=end(w,b);
            for(size_t i=s;i<e;i++){w->powers[pi(w,g,j,i)]=x;if(i+1<e)x=em(x,w->z[g][j]);}
        }
    }
}
static E dot_base(const F*a,const E*p,size_t n){assert(n);E x={{a[0],0,0,0}};for(size_t i=1;i<n;i++)x=ea(x,scale(p[i],a[i]));return x;}
static void evaluate(Work*w,int full){
    if(full){
        #pragma omp parallel for schedule(static)
        for(int job=0;job<ROWS*MAX_ROOTS;job++){
            int r=job/MAX_ROOTS,j=job%MAX_ROOTS,g=group(w,r);if(j>=w->d[g])continue;
            w->vals[job]=dot_base(w->input+r*w->n,w->powers+pi(w,g,j,0),w->n);
        }
    }else{
        #pragma omp parallel for schedule(static)
        for(size_t job=0;job<ROWS*MAX_ROOTS*w->nb;job++){
            int r=(int)(job/(MAX_ROOTS*w->nb)),j=(int)((job/w->nb)%MAX_ROOTS),g=group(w,r);size_t b=job%w->nb;
            if(j>=w->d[g])continue;
            /* First local coefficient has unit power. */
            size_t s=b*w->b,e=end(w,b);const F*a=w->input+r*w->n+s;const E*p=w->powers+pi(w,g,j,0);
            E v={{a[0],0,0,0}};for(size_t i=1;i<e-s;i++)v=ea(v,scale(p[i],a[i]));
            w->cache[ci(w,r,j,b)]=v;
        }
        #pragma omp parallel for schedule(static)
        for(int job=0;job<ROWS*MAX_ROOTS;job++){
            int r=job/MAX_ROOTS,j=job%MAX_ROOTS,g=group(w,r);if(j>=w->d[g])continue;
            E v=w->cache[ci(w,r,j,0)];for(size_t b=1;b<w->nb;b++)v=ea(v,em(w->cache[ci(w,r,j,b)],w->starts[si(w,g,j,b)]));
            w->vals[job]=v;
        }
    }
}
static void interpolate(Work*w){
    for(int r=0;r<ROWS;r++){
        int g=group(w,r),d=w->d[g];E a[MAX_ROOTS],poly[MAX_ROOTS]={ZERO,ZERO,ZERO};
        /* Newton coefficients from successive divided differences. */
        E dd[MAX_ROOTS];for(int j=0;j<d;j++)dd[j]=w->vals[r*MAX_ROOTS+j];
        a[0]=dd[0];for(int k=1;k<d;k++){for(int j=0;j<d-k;j++)dd[j]=em(es(dd[j+1],dd[j]),w->delta[g][j][j+k]);a[k]=dd[0];}
        poly[0]=a[d-1];int degree=0;
        for(int k=d-2;k>=0;k--){poly[degree+1]=poly[degree];for(int j=degree;j>0;j--)poly[j]=es(poly[j-1],em(poly[j],w->z[g][k]));poly[0]=es(a[k],em(poly[0],w->z[g][k]));degree++;}
        for(int j=0;j<d;j++)w->u[r*MAX_ROOTS+j]=poly[j];
    }
}
static void mix_coeffs(Work*w){
    /* This challenge is available only after the out-of-domain values and
       their interpolants have been committed in the actual protocol. */
    E a=ONE;for(int r=0;r<ROWS;r++){w->weight[r]=a;if(r+1<ROWS)a=em(a,w->mix);}
    #pragma omp parallel for schedule(static)
    for(size_t job=0;job<GROUPS*w->nb;job++){
        int g=(int)(job/w->nb);size_t b=job%w->nb,s=b*w->b,e=end(w,b);
        for(size_t i=s;i<e;i++){
            int r=w->first[g];E v=scale(w->weight[r],w->input[(size_t)r*w->n+i]);
            for(r++;r<w->first[g+1];r++)v=ea(v,scale(w->weight[r],w->input[(size_t)r*w->n+i]));
            if(i<(size_t)w->d[g])for(r=w->first[g];r<w->first[g+1];r++)v=es(v,em(w->weight[r],w->u[r*MAX_ROOTS+i]));
            w->numer[g*w->n+i]=v;
        }
    }
}
/* Construct all boundary states from original numerator tails.  The reuse
   path gets their block values from the evaluation cache, with no extra
   coefficient scan. The fresh control recomputes each block by Horner. */
static void boundaries(Work*w,int reuse){
    /* All local block evaluations/weighted sums are independently parallel,
       including the no-cache control. Reuse the carry array for this phase. */
    #pragma omp parallel for schedule(static)
    for(size_t job=0;job<GROUPS*MAX_ROOTS*w->nb;job++){
        int g=(int)(job/(MAX_ROOTS*w->nb)),j=(int)((job/w->nb)%MAX_ROOTS);size_t b=job%w->nb;
        if(j>=w->d[g]||!b)continue;
        E local;
        if(reuse){
            int r=w->first[g];local=em(w->weight[r],w->cache[ci(w,r,j,b)]);
            for(r++;r<w->first[g+1];r++)local=ea(local,em(w->weight[r],w->cache[ci(w,r,j,b)]));
        }else{
            size_t s=b*w->b,e=end(w,b);local=w->numer[g*w->n+e-1];
            for(size_t i=e-1;i-->s;)local=ea(em(w->z[g][j],local),w->numer[g*w->n+i]);
        }
        w->carry[si(w,g,j,b)]=local;
    }
    #pragma omp parallel for schedule(static)
    for(int job=0;job<GROUPS*MAX_ROOTS;job++){
        int g=job/MAX_ROOTS,j=job%MAX_ROOTS;if(j>=w->d[g])continue;
        E jump=epow(w->z[g][j],w->b),tail=ZERO;
        for(size_t b=w->nb;b-->0;){
            E local=b?w->carry[si(w,g,j,b)]:ZERO;
            w->carry[si(w,g,j,b)]=tail;
            if(!b)break; /* all U coefficients lie in block zero */
            tail=b==w->nb-1?local:ea(local,em(jump,tail));
        }
    }
    #pragma omp parallel for schedule(static)
    for(size_t job=0;job<GROUPS*w->nb;job++){
        int g=(int)(job/w->nb),d=w->d[g];size_t b=job%w->nb;E dd[MAX_ROOTS];
        for(int j=0;j<d;j++)dd[j]=w->carry[si(w,g,j,b)];
        for(int k=1;k<d;k++){
            for(int j=0;j<d-k;j++)dd[j]=em(es(dd[j+1],dd[j]),w->delta[g][j][j+k]);
            w->carry[si(w,g,k,b)]=dd[0];
        }
    }
}
static int divide(Work*w,int blocked){
    if(!blocked){
        #pragma omp parallel for schedule(static)
        for(int g=0;g<GROUPS;g++){
            int ok=1;E*p=w->numer+g*w->n;
            for(int j=0;j<w->d[g];j++){
                E cur=ZERO,z=w->z[g][j];for(size_t i=w->n;i-->0;){E next=ea(em(z,cur),p[i]);p[i]=cur;cur=next;}
                ok&=eq(cur,ZERO);
            }
            w->ok[g*w->nb]=ok;
        }
        return w->ok[0]&&w->ok[w->nb];
    }
    #pragma omp parallel for schedule(static)
    for(size_t job=0;job<GROUPS*w->nb;job++){
        int g=(int)(job/w->nb),ok=1;size_t b=job%w->nb,s=b*w->b,e=end(w,b);E*p=w->numer+g*w->n;
        for(int j=0;j<w->d[g];j++){
            E cur=w->carry[si(w,g,j,b)],z=w->z[g][j];if(b==w->nb-1)ok&=eq(cur,ZERO);
            for(size_t i=e;i-->s;){E next=ea(em(z,cur),p[i]);p[i]=cur;cur=next;}
            E want=b?w->carry[si(w,g,j,b-1)]:ZERO;ok&=eq(cur,want);
        }
        w->ok[job]=ok;
    }
    int ok=1;for(size_t j=0;j<GROUPS*w->nb;j++)ok&=w->ok[j];return ok;
}
static void finish(Work*w){
    #pragma omp parallel for schedule(static)
    for(size_t i=0;i<w->n;i++){
        E a=ea(w->numer[i],w->numer[w->n+i]);size_t j=bitrev(i,w->n);for(int k=0;k<4;k++)w->output[k*w->n+j]=a.x[k];
    }
}
static int apply(Work*w,int mode){
    prepare(w,mode==0);evaluate(w,mode==0);interpolate(w);mix_coeffs(w);
    if(mode>=2)boundaries(w,mode>=3);
    if(!divide(w,mode>=2))return 0;
    finish(w);return 1;
}
/* Independent small oracle: polynomial Horner, and coefficient identity
   sum(weight*(P-U)) == product(X-z_j)*quotient. */
static void oracle(const Work*w){
    for(int r=0;r<ROWS;r++){
        int g=group(w,r),d=w->d[g];for(int j=0;j<d;j++){
            E a=ZERO,b=ZERO,z=w->z[g][j];for(size_t i=w->n;i-->0;){E v={{w->input[r*w->n+i],0,0,0}};a=ea(em(a,z),v);}for(int k=d;k-->0;)b=ea(em(b,z),w->u[r*MAX_ROOTS+k]);assert(eq(a,w->vals[r*MAX_ROOTS+j])&&eq(a,b));
        }
    }
    for(int g=0;g<GROUPS;g++){
        E divisor[MAX_ROOTS+1]={ONE,ZERO,ZERO,ZERO};int d=w->d[g];
        for(int j=0;j<d;j++){divisor[j+1]=divisor[j];for(int k=j;k>0;k--)divisor[k]=es(divisor[k-1],em(w->z[g][j],divisor[k]));divisor[0]=es(ZERO,em(w->z[g][j],divisor[0]));}
        for(size_t i=0;i<w->n+(size_t)d;i++){
            E a=ZERO,b=ZERO;for(int r=w->first[g];r<w->first[g+1];r++){
                E v={{i<w->n?w->input[r*w->n+i]:0,0,0,0}};if(i<(size_t)d)v=es(v,w->u[r*MAX_ROOTS+i]);a=ea(a,em(w->weight[r],v));
            }
            for(int k=0;k<=d;k++)if(i>=(size_t)k&&i-k<w->n)b=ea(b,em(divisor[k],w->numer[g*w->n+i-k]));
            assert(eq(a,b));
        }
    }
    for(size_t i=0;i<w->n;i++){E a=ea(w->numer[i],w->numer[w->n+i]);size_t j=bitrev(i,w->n);for(int k=0;k<4;k++)assert(w->output[k*w->n+j]==a.x[k]);}
}
static void check_equal(const Work*w,const E*vals,const E*u,const E*num,const F*out){
    for(int r=0;r<ROWS;r++)for(int j=0;j<w->d[group(w,r)];j++){
        assert(eq(w->vals[r*MAX_ROOTS+j],vals[r*MAX_ROOTS+j]));assert(eq(w->u[r*MAX_ROOTS+j],u[r*MAX_ROOTS+j]));
    }
    assert(memcmp(w->numer,num,GROUPS*w->n*sizeof(E))==0);assert(memcmp(w->output,out,4*w->n*sizeof(F))==0);
}
static int small(void){int cases=0;
    for(size_t n=1;n<=32;n*=2)for(int d0=1;d0<=MAX_ROOTS&&d0<=(int)n;d0++)for(int d1=1;d1<=MAX_ROOTS&&d1<=(int)n;d1++)for(int mode=0;mode<4;mode++){
        Work w;create(&w,n,d0,d1,20261205,mode);/* force multi-block small cases */w.b=n>=4?n/4:n;if(w.b<(size_t)(d0>d1?d0:d1))w.b=n;w.nb=n/w.b;
        /* Reallocate block-dependent scratch for the forced tile geometry. */
        free(w.starts);free(w.cache);free(w.carry);free(w.ok);w.starts=alloc(GROUPS*MAX_ROOTS*w.nb,sizeof(E));w.cache=alloc(ROWS*MAX_ROOTS*w.nb,sizeof(E));w.carry=alloc(GROUPS*MAX_ROOTS*w.nb,sizeof(E));w.ok=alloc(GROUPS*w.nb,sizeof(int));
        assert(apply(&w,0));oracle(&w);E *num=alloc(GROUPS*n,sizeof(E)),vals[ROWS*MAX_ROOTS],u[ROWS*MAX_ROOTS];F*out=alloc(4*n,sizeof(F));memcpy(num,w.numer,GROUPS*n*sizeof(E));memcpy(vals,w.vals,sizeof(vals));memcpy(u,w.u,sizeof(u));memcpy(out,w.output,4*n*sizeof(F));
        for(int m=1;m<METHODS;m++){assert(apply(&w,m));check_equal(&w,vals,u,num,out);}
        if(mode==0){
            /* A wrong constant numerator coefficient has nonzero remainder. */
            for(int blocked=0;blocked<=1;blocked++){
                prepare(&w,0);evaluate(&w,0);interpolate(&w);mix_coeffs(&w);
                if(blocked)boundaries(&w,1);
                w.numer[0].x[0]=add(w.numer[0].x[0],1);assert(!divide(&w,blocked));
            }
            if(w.nb>1){prepare(&w,0);evaluate(&w,0);interpolate(&w);mix_coeffs(&w);w.cache[ci(&w,0,0,1)].x[0]=add(w.cache[ci(&w,0,0,1)].x[0],1);boundaries(&w,1);assert(!divide(&w,1));}
        }
        free(num);free(out);destroy(&w);cases++;
    }return cases;
}
static void measure(size_t n,int d0,int d1,int threads,int rotation,int repeats){
    Work w;create(&w,n,d0,d1,20261205,0);omp_set_num_threads(threads);
    assert(apply(&w,0));E *num=alloc(GROUPS*n,sizeof(E)),vals[ROWS*MAX_ROOTS],u[ROWS*MAX_ROOTS];F*out=alloc(4*n,sizeof(F));memcpy(num,w.numer,GROUPS*n*sizeof(E));memcpy(vals,w.vals,sizeof(vals));memcpy(u,w.u,sizeof(u));memcpy(out,w.output,4*n*sizeof(F));
    for(int m=0;m<METHODS;m++){assert(apply(&w,m));check_equal(&w,vals,u,num,out);}
    double elapsed[METHODS][9];assert(repeats<=9);
#ifdef COUNT_OPS
    uint64_t aa[METHODS],mm[METHODS];assert(threads==1);
#endif
    for(int r=0;r<repeats;r++)for(int j=0;j<METHODS;j++){
        int m=(j+rotation+r)%METHODS;memset(w.numer,0xa5,GROUPS*n*sizeof(E));memset(w.output,0xa5,4*n*sizeof(F));
#ifdef COUNT_OPS
        adds=muls=0;
#endif
        double t=now();int ok=apply(&w,m);elapsed[m][r]=now()-t;
#ifdef COUNT_OPS
        aa[m]=adds;mm[m]=muls;
#endif
        assert(ok);check_equal(&w,vals,u,num,out);
    }
    printf("{\"n\":%zu,\"roots\":[%d,%d],\"threads\":%d,\"methods\":[",n,d0,d1,threads);
    for(int m=0;m<METHODS;m++){
        printf("%s{\"name\":\"%s\"",m?",":"",names[m]);
#ifdef COUNT_OPS
        printf(",\"add_sub\":%" PRIu64 ",\"mul\":%" PRIu64,aa[m],mm[m]);
#else
        printf(",\"seconds\":[");for(int r=0;r<repeats;r++)printf("%s%.9f",r?",":"",elapsed[m][r]);printf("]");
#endif
        printf("}");
    }
    printf("]}");free(num);free(out);destroy(&w);
#ifdef COUNT_OPS
    (void)elapsed;
#endif
}
int main(int argc,char**argv){
    int rotation=argc>1?atoi(argv[1]):0,repeats=argc>2?atoi(argv[2]):5,threads=argc>3?atoi(argv[3]):1;assert(rotation>=0&&rotation<METHODS&&repeats>=1&&repeats<=9&&(threads==1||threads==4));
    omp_set_dynamic(0);omp_set_num_threads(1);int cases=small();
    printf("{\"small_fixtures\":%d,\"tile\":%d,\"rotation\":%d,\"repeats\":%d,\"cases\":[",cases,TILE,rotation,repeats);
    measure(8192,1,1,threads,rotation,repeats);printf(",");measure(65536,1,1,threads,rotation,repeats);printf(",");measure(65536,3,1,threads,rotation,repeats);printf("]}\n");return 0;
}
