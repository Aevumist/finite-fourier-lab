/* Exact check-polynomial split and LDE reuse, public synthetic arithmetic.
 * Standalone C kernel comparison; not a STARK or a production HAL benchmark. */
#define _POSIX_C_SOURCE 200809L
#ifdef NDEBUG
#error "Validation requires assertions enabled"
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <assert.h>
#define P UINT32_C(2013265921)
#define TOP UINT32_C(137)
#define BASE "947629f6fea4a25529c3120b04ca90447f1a7cee8a80076cb467ed3c2b4b9e57"
#define UPSTREAM "22c5fb90522cb4d9427d4af6c05e747d20be2b7f"
typedef uint32_t F;
#ifdef COUNT_OPS
static uint64_t additions, multiplications;
#define ADD_COUNT() (++additions)
#define MUL_COUNT() (++multiplications)
#else
#define ADD_COUNT() ((void)0)
#define MUL_COUNT() ((void)0)
#endif
static inline F add(F a,F b){ ADD_COUNT(); F s=a+b;return s>=P?s-P:s; }
static inline F sub(F a,F b){ADD_COUNT();return a>=b?a-b:a+P-b;}
static inline F mul(F a,F b){MUL_COUNT();return (F)((uint64_t)a*b%P);}
static F power(F a,uint64_t e){F z=1;while(e){if(e&1)z=mul(z,a);a=mul(a,a);e>>=1;}return z;}
static F root(size_t n,int inv){F w=power(TOP,(UINT64_C(1)<<27)/n);return inv?power(w,P-2):w;}
static void *alloc(size_t n){void *a=malloc(n);if(!a)abort();return a;}
static size_t rev(size_t x,unsigned k){size_t r=0;while(k--){r=(r<<1)|(x&1);x>>=1;}return r;}
static unsigned lg(size_t n){unsigned k=0;while(n>1){n>>=1;k++;}return k;}
static void bitrev(F *a,size_t n){
    for(size_t i=1,j=0;i<n;i++){
        size_t h=n/2;while(j&h){j^=h;h/=2;}j^=h;
        if(j>i){F t=a[i];a[i]=a[j];a[j]=t;}
    }
}
typedef struct{size_t n,m;F *fw,*iv,*twist;F inv_m,inv4;} Plan;
static Plan plan_new(size_t n){
    assert(n && !(n&(n-1)) && n<=(1U<<25));
    Plan p={n,4*n,NULL,NULL,NULL,0,0};
    p.fw=alloc((p.m-1)*sizeof(F));p.iv=alloc((p.m-1)*sizeof(F));p.twist=alloc(3*n*sizeof(F));
    for(size_t h=1;h<p.m;h*=2){F w=root(2*h,0),v=root(2*h,1),a=1,b=1;
        for(size_t j=0;j<h;j++){p.fw[h-1+j]=a;p.iv[h-1+j]=b;a=mul(a,w);b=mul(b,v);}}
    unsigned k=lg(n);F w=root(p.m,0);for(size_t c=1;c<=3;c++){F a=1,b=power(w,c);for(size_t j=0;j<n;j++){p.twist[(c-1)*n+rev(j,k)]=a;a=mul(a,b);}}
    p.inv_m=power((F)p.m,P-2);p.inv4=power(4,P-2);return p;
}
static void plan_free(Plan *p){free(p->fw);free(p->iv);free(p->twist);}
/* Identical unit-twiddle-skipping radix-two operations in both paths. */
static void dif_stage(F *a,size_t len,size_t h,const F *iv){
    const F *w=iv+h-1;for(size_t i=0;i<len;i+=2*h){F *x=a+i,*y=x+h;F u=x[0],v=y[0];x[0]=add(u,v);y[0]=sub(u,v);
        for(size_t j=1;j<h;j++){u=x[j];v=y[j];x[j]=add(u,v);y[j]=mul(sub(u,v),w[j]);}}
}
static void dif_finish(F *a,size_t len,size_t h,const F *iv,F norm){
    while(h>1){dif_stage(a,len,h,iv);h/=2;}
    if(h==1){for(size_t i=0;i<len;i+=2){F u=a[i],v=a[i+1];a[i]=mul(add(u,v),norm);a[i+1]=mul(sub(u,v),norm);}}
    else if(norm!=1){for(size_t i=0;i<len;i++)a[i]=mul(a[i],norm);}
}
static void dit(F *a,size_t len,size_t h,const F *fw){
    for(;h<len;h*=2){const F *w=fw+h-1;for(size_t i=0;i<len;i+=2*h){F *x=a+i,*y=x+h;F u=x[0],v=y[0];x[0]=add(u,v);y[0]=sub(u,v);
        for(size_t j=1;j<h;j++){u=x[j];v=mul(y[j],w[j]);x[j]=add(u,v);y[j]=sub(u,v);}}}
}
/* All four residue rows appear in bit-reversed residue order, as upstream.
 * Within each row, the final coefficients and evaluations are natural order. */
static void baseline(const Plan *p,const F *input,F *coeff,F *out,size_t planes){
    size_t n=p->n,m=p->m;
    for(size_t a=0;a<planes;a++){
        F *v=coeff+a*m;memcpy(v,input+a*m,m*sizeof(F));dif_finish(v,m,m/2,p->iv,p->inv_m);
        for(size_t r=0;r<4;r++){F *c=v+r*n,*o=out+(4*a+r)*m;
            for(size_t j=0;j<n;j++){o[4*j]=o[4*j+1]=o[4*j+2]=o[4*j+3]=c[j];}
            dit(o,m,4,p->fw);bitrev(c,n);}}
}
static void reuse_cosets(const Plan *p,const F *input,F *coeff,F *out,F *scratch,size_t planes){
    size_t n=p->n,m=p->m;
    for(size_t a=0;a<planes;a++){
        F *v=coeff+a*m;memcpy(v,input+a*m,m*sizeof(F));dif_stage(v,m,m/2,p->iv);dif_stage(v,m,m/4,p->iv);
        for(size_t r=0;r<4;r++){F *c=v+r*n,*o=out+(4*a+r)*m;
            /* v contains 4*g_r evaluated at the n-th roots, before interpolation. */
            for(size_t j=0;j<n;j++)o[4*j]=mul(c[j],p->inv4);
            dif_finish(c,n,n/2,p->iv,p->inv_m);
            for(size_t t=1;t<=3;t++){
                const F *w=p->twist+(t-1)*n;scratch[0]=c[0];for(size_t j=1;j<n;j++)scratch[j]=mul(c[j],w[j]);
                dit(scratch,n,1,p->fw);for(size_t j=0;j<n;j++)o[4*j+t]=scratch[j];
            }
            bitrev(c,n);
        }
    }
}
/* Strong conventional comparison: four n-point evaluations, not one m-point
 * expanded NTT. It computes every coset from coefficients, including coset 0. */
static void all_cosets(const Plan *p,const F *input,F *coeff,F *out,F *scratch,size_t planes){
    size_t n=p->n,m=p->m;
    for(size_t a=0;a<planes;a++){
        F *v=coeff+a*m;memcpy(v,input+a*m,m*sizeof(F));dif_finish(v,m,m/2,p->iv,p->inv_m);
        for(size_t r=0;r<4;r++){F *c=v+r*n,*o=out+(4*a+r)*m;
            for(size_t t=0;t<=3;t++){
                if(!t)memcpy(scratch,c,n*sizeof(F));
                else{const F *w=p->twist+(t-1)*n;scratch[0]=c[0];for(size_t j=1;j<n;j++)scratch[j]=mul(c[j],w[j]);}
                dit(scratch,n,1,p->fw);for(size_t j=0;j<n;j++)o[4*j+t]=scratch[j];
            }
            bitrev(c,n);
        }
    }
}
/* DIT with two expansion bits never mixes distinct indices modulo four.
 * Keep the already known coset 0 and evaluate the other three lanes in place.
 * This uses the original twiddle table, with no additional scratch or twists. */
static void dit_three(F *a,size_t len,const F *fw){
    for(size_t h=4;h<len;h*=2){const F *w=fw+h-1;
        for(size_t i=0;i<len;i+=2*h){F *x=a+i,*y=x+h;
            for(size_t j=0;j<h;j+=4){
                for(size_t c=1;c<4;c++){size_t k=j+c;F u=x[k],v=mul(y[k],w[k]);x[k]=add(u,v);y[k]=sub(u,v);}
            }
        }
    }
}
static void reuse_pruned(const Plan *p,const F *input,F *coeff,F *out,size_t planes){
    size_t n=p->n,m=p->m;
    for(size_t a=0;a<planes;a++){
        F *v=coeff+a*m;memcpy(v,input+a*m,m*sizeof(F));dif_stage(v,m,m/2,p->iv);dif_stage(v,m,m/4,p->iv);
        for(size_t r=0;r<4;r++){F *c=v+r*n,*o=out+(4*a+r)*m;
            for(size_t j=0;j<n;j++)o[4*j]=mul(c[j],p->inv4);
            dif_finish(c,n,n/2,p->iv,p->inv_m);
            for(size_t j=0;j<n;j++)o[4*j+1]=o[4*j+2]=o[4*j+3]=c[j];
            dit_three(o,m,p->fw);bitrev(c,n);
        }
    }
}
/* Full-lane control with the same group-of-four loop structure as pruning.
 * This separates savings from compiler changes caused by a different loop. */
static void dit_four(F *a,size_t len,const F *fw){
    for(size_t h=4;h<len;h*=2){const F *w=fw+h-1;
        for(size_t i=0;i<len;i+=2*h){F *x=a+i,*y=x+h;
            F u=x[0],v=y[0];x[0]=add(u,v);y[0]=sub(u,v);
            for(size_t c=1;c<4;c++){u=x[c];v=mul(y[c],w[c]);x[c]=add(u,v);y[c]=sub(u,v);}
            for(size_t j=4;j<h;j+=4){
                for(size_t c=0;c<4;c++){size_t k=j+c;u=x[k];v=mul(y[k],w[k]);x[k]=add(u,v);y[k]=sub(u,v);}
            }
        }
    }
}
static void grouped_full(const Plan *p,const F *input,F *coeff,F *out,size_t planes){
    size_t n=p->n,m=p->m;
    for(size_t a=0;a<planes;a++){
        F *v=coeff+a*m;memcpy(v,input+a*m,m*sizeof(F));dif_finish(v,m,m/2,p->iv,p->inv_m);
        for(size_t r=0;r<4;r++){F *c=v+r*n,*o=out+(4*a+r)*m;
            for(size_t j=0;j<n;j++){o[4*j]=o[4*j+1]=o[4*j+2]=o[4*j+3]=c[j];}
            dit_four(o,m,p->fw);bitrev(c,n);
        }
    }
}
#define METHODS 6
/* Method 4 is an independent execution of exactly method 0 (A/A control). */
static void apply(unsigned method,const Plan *p,const F *x,F *c,F *y,F *s,size_t planes){
    switch(method){
    case 0:case 4:baseline(p,x,c,y,planes);break;
    case 1:all_cosets(p,x,c,y,s,planes);break;
    case 2:reuse_cosets(p,x,c,y,s,planes);break;
    case 3:reuse_pruned(p,x,c,y,planes);break;
    case 5:grouped_full(p,x,c,y,planes);break;
    default:abort();
    }
}
static uint64_t rng(uint64_t *s){*s=*s*UINT64_C(6364136223846793005)+1;return *s;}
static void fixture(F *a,size_t n,uint64_t seed){for(size_t i=0;i<n;i++)a[i]=(F)(rng(&seed)%P);}
static void equal(const F *a,const F *b,size_t n){if(memcmp(a,b,n*sizeof(F)))abort();}
static void dense_check(const Plan *p,const F *x,const F *c,const F *y,size_t planes){
    size_t n=p->n,m=p->m;F w=root(m,0),v=root(m,1);
    for(size_t a=0;a<planes;a++)for(size_t b=0;b<4;b++){
        size_t r=rev(b,2);for(size_t k=0;k<n;k++){
            F s=0,z=1,step=power(v,4*k+r);for(size_t j=0;j<m;j++){s=add(s,mul(x[a*m+j],z));z=mul(z,step);}
            assert(c[(4*a+b)*n+k]==mul(s,p->inv_m));}
        for(size_t j=0;j<m;j++){F s=0,z=1,step=power(w,j);for(size_t k=0;k<n;k++){s=add(s,mul(c[(4*a+b)*n+k],z));z=mul(z,step);}
            assert(y[(4*a+b)*m+j]==s);}}
}
static unsigned tests(void){unsigned count=0;
    assert(power(TOP,UINT64_C(1)<<27)==1&&power(TOP,UINT64_C(1)<<26)==P-1);
    for(size_t n=1;n<=32;n*=2){Plan p=plan_new(n);size_t m=p.m;F *x=alloc(m*sizeof(F)),*c=alloc(m*sizeof(F)),*d=alloc(m*sizeof(F)),*y=alloc(4*m*sizeof(F)),*z=alloc(4*m*sizeof(F)),*s=alloc(n*sizeof(F));
        for(size_t b=0;b<=m;b++){if(b==m)fixture(x,m,20261205);else{memset(x,0,m*sizeof(F));x[b]=1;}
            baseline(&p,x,c,y,1);dense_check(&p,x,c,y,1);for(unsigned method=1;method<METHODS;method++){apply(method,&p,x,d,z,s,1);equal(c,d,m);equal(y,z,4*m);}count++;}
        free(x);free(c);free(d);free(y);free(z);free(s);plan_free(&p);}
    return count;
}
static double now(void){struct timespec t;assert(clock_gettime(CLOCK_MONOTONIC,&t)==0);return (double)t.tv_sec+(double)t.tv_nsec*1e-9;}
static uint64_t ntt_add(size_t n){return n*lg(n);}
static uint64_t ntt_mul(size_t n){return n*lg(n)/2-n+1;}
static void run(size_t n,unsigned repeats,uint64_t seed,unsigned rotation){
    const size_t planes=4,m=4*n,nc=m*planes,ny=4*m*planes;double t=now();Plan p=plan_new(n);double setup=(now()-t)*1e3;
    F *x=alloc(nc*sizeof(F)),*c=alloc(nc*sizeof(F)),*d=alloc(nc*sizeof(F)),*y=alloc(ny*sizeof(F)),*z=alloc(ny*sizeof(F)),*s=alloc(n*sizeof(F));
    fixture(x,nc,seed);baseline(&p,x,c,y,planes);
    /* Keep the baseline oracle untouched. The candidates share identical
     * poisoned output buffers, with comparison outside every timer. */
    for(unsigned method=0;method<METHODS;method++){apply(method,&p,x,d,z,s,planes);equal(c,d,nc);equal(y,z,ny);}
    uint64_t a0=planes*(ntt_add(m)+4*lg(n)*m),m0=planes*(ntt_mul(m)+m+4*(lg(n)*m/2-n+1));
    uint64_t a1=planes*(ntt_add(m)+12*ntt_add(n)),m1=planes*(ntt_mul(m)+m+4*n+12*(ntt_mul(n)+n-1));
    assert(a0-a1==planes*4*ntt_add(n));assert(m0-m1==(uint64_t)planes*4*(ntt_mul(n)-n));
    printf("{\"n\":%zu,\"planes\":%zu,\"independent_inputs\":%zu,\"coefficient_outputs\":%zu,\"evaluation_outputs\":%zu,\"seed\":%llu",n,planes,nc,nc,ny,(unsigned long long)seed);
#ifdef COUNT_OPS
    (void)setup;(void)repeats;(void)rotation;
    printf(",\"executed_counts\":[");
    for(unsigned method=0;method<METHODS;method++){
        additions=0;multiplications=0;
        apply(method,&p,x,d,z,s,planes);
        int reduced=method==2||method==3;
        assert(additions==(reduced?a1:a0));assert(multiplications==(reduced?m1:m0));
        equal(c,d,nc);equal(y,z,ny);
        printf("%s[%llu,%llu]",method?",":"",(unsigned long long)additions,(unsigned long long)multiplications);
    }
#else
    printf(",\"setup_ms\":%.6f,\"samples_ms\":[",setup);
    double *times=alloc(METHODS*repeats*sizeof(double));
    for(unsigned i=0;i<repeats;i++){
        for(unsigned u=0;u<METHODS;u++){unsigned method=(rotation+i+u)%METHODS;
            memset(d,255,nc*sizeof(F));memset(z,255,ny*sizeof(F));
            t=now();apply(method,&p,x,d,z,s,planes);times[method*repeats+i]=(now()-t)*1e3;
            equal(c,d,nc);equal(y,z,ny);
        }
    }
    for(unsigned method=0;method<METHODS;method++){
        printf("%s[",method?",":"");for(unsigned i=0;i<repeats;i++){printf("%s%.6f",i?",":"",times[method*repeats+i]);}printf("]");
    }
    free(times);
#endif
    printf("],\"baseline_add\":%llu,\"baseline_mul\":%llu,\"reuse_add\":%llu,\"reuse_mul\":%llu,\"ntt_plan_bytes\":%zu,\"coset_twist_bytes\":%zu,\"coset_scratch_bytes\":%zu,\"pruned_extra_scratch_bytes\":0,\"exact\":true}",(unsigned long long)a0,(unsigned long long)m0,(unsigned long long)a1,(unsigned long long)m1,2*(m-1)*sizeof(F),3*n*sizeof(F),n*sizeof(F));
    free(x);free(c);free(d);free(y);free(z);free(s);plan_free(&p);
}
int main(int argc,char **argv){unsigned repeats=argc>1?(unsigned)strtoul(argv[1],NULL,10):7;assert(repeats>=3&&repeats<=31);
    unsigned rotation=argc>2?(unsigned)strtoul(argv[2],NULL,10):0;assert(rotation<METHODS);
    unsigned count=tests();printf("{\"schema\":3,\"base\":\"" BASE "\",\"upstream\":\"" UPSTREAM "\",\"basis_and_random_cases\":%u,\"rotation\":%u,\"repeats\":%u,\"methods\":[\"expanded-native\",\"all-cosets\",\"reuse-cosets\",\"reuse-pruned\",\"expanded-control\",\"grouped-full\"],\"cases\":[",count,rotation,repeats);
    run(8192,repeats,20261205,rotation);printf(",");run(65536,repeats,20261206,(rotation+2)%METHODS);printf("]}\n");return 0;
}
