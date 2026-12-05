#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Independent public arithmetic experiment; Montgomery representation with
 * R=2^32 and Fp4=Fp[t]/(t^4+11). No transcript or protocol changes. */
typedef uint32_t F;
typedef struct { F x[4]; } E;
#define P UINT32_C(2013265921)
#define PINV UINT32_C(0x88000001)
#define R2 UINT32_C(1172168163)
#define ONE UINT32_C(268435454)
#define MAX_ROUNDS 7
#define METHODS 8
static const char *names[METHODS]={"coeff-ext", "coeff-matrix", "coeff-lazy4", "coeff-wide", "checkpoint-wide", "coeff-wide-control", "pair-inverse", "pair-coeff"};
typedef struct { uint64_t add,mul,weight_decode,wide_products,wide_adds,wide_mods,fold_points,ntt_add,ntt_mul; } Count;
static Count count;
#ifdef COUNT_OPS
#define INC(x,n) (count.x+=(uint64_t)(n))
#else
#define INC(x,n) ((void)0)
#endif
static F red(uint64_t v) {
    uint32_t a=(uint32_t)(0u-(uint32_t)v)*PINV;
    uint64_t h=(v+(uint64_t)a*P)>>32;
    return (F)(h>=P?h-P:h);
}
static F fa(F x,F y){INC(add,1);F t=x+y;return t>=P?t-P:t;}
static F fs(F x,F y){INC(add,1);return x>=y?x-y:x+P-y;}
static F fm(F x,F y){INC(mul,1);return red((uint64_t)x*y);}
static F enc(F x){return red((uint64_t)x*R2);}
static F dec(F x){return red(x);}
static F fpow(F a,uint32_t b){F r=ONE;while(b){if(b&1)r=fm(r,a);b>>=1;if(b)a=fm(a,a);}return r;}
static E eadd(E a,E b){for(int i=0;i<4;i++)a.x[i]=fa(a.x[i],b.x[i]);return a;}
static E emul(E a,E b){
    F beta=enc(P-11);E c;
    c.x[0]=fa(fm(a.x[0],b.x[0]),fm(beta,fa(fa(fm(a.x[1],b.x[3]),fm(a.x[2],b.x[2])),fm(a.x[3],b.x[1]))));
    c.x[1]=fa(fa(fm(a.x[0],b.x[1]),fm(a.x[1],b.x[0])),fm(beta,fa(fm(a.x[2],b.x[3]),fm(a.x[3],b.x[2]))));
    c.x[2]=fa(fa(fa(fm(a.x[0],b.x[2]),fm(a.x[1],b.x[1])),fm(a.x[2],b.x[0])),fm(beta,fm(a.x[3],b.x[3])));
    c.x[3]=fa(fa(fa(fm(a.x[0],b.x[3]),fm(a.x[1],b.x[2])),fm(a.x[2],b.x[1])),fm(a.x[3],b.x[0]));return c;
}
/* Independent canonical-residue convolution for the small oracle. */
static E eoracle(E a,E b){uint64_t z[7]={0};for(int i=0;i<4;i++)for(int j=0;j<4;j++)z[i+j]=(z[i+j]+(uint64_t)dec(a.x[i])*dec(b.x[j]))%P;E c;for(int i=0;i<4;i++)c.x[i]=enc((F)((z[i]+(i<3?(P-11)*z[i+4]:0))%P));return c;}
static size_t bitrev(size_t x,unsigned k){size_t r=0;while(k--){r=(r<<1)|(x&1);x>>=1;}return r;}
static unsigned lg(size_t n){assert(n&&!(n&(n-1)));unsigned k=0;while(n>1){n>>=1;k++;}return k;}
static F root(size_t n){assert(lg(n)<=27);return fpow(enc(137),(uint32_t)((UINT32_C(1)<<27)/n));}
static uint64_t rng=20261205;
static F random_raw(void){rng=rng*UINT64_C(6364136223846793005)+1;return (F)((rng>>32)%P);}
static F *alloc(size_t n){F *x=malloc(n*sizeof(*x));assert(x);return x;}
static void permute(F *a,size_t n){unsigned k=lg(n);for(size_t j=0;j<n;j++){size_t q=bitrev(j,k);if(j<q){F t=a[j];a[j]=a[q];a[q]=t;}}}

typedef struct {size_t n,domain;unsigned rounds;size_t end;F *fw,*iv;} Plan;
static Plan plan(size_t n,size_t min){Plan p={.n=n,.domain=4*n,.end=n};while(p.end>min){assert(p.end>=16 && !(p.end%16) && p.rounds<MAX_ROUNDS);p.end/=16;p.rounds++;}assert(p.rounds>0);p.fw=alloc(p.domain-1);p.iv=alloc(p.domain-1);for(size_t h=1;h<p.domain;h*=2){F w=root(2*h),v=fpow(w,P-2),a=ONE,b=ONE;for(size_t j=0;j<h;j++){p.fw[h-1+j]=a;p.iv[h-1+j]=b;a=fm(a,w);b=fm(b,v);}}return p;}
static void plan_free(Plan *p){free(p->fw);free(p->iv);}
static void dit_stage(F *a,size_t n,size_t h,const F *tw){
    for(size_t k=0;k<n;k+=2*h){F x=a[k],y=a[k+h];a[k]=fa(x,y);a[k+h]=fs(x,y);for(size_t j=1;j<h;j++){F u=a[k+j],v=fm(a[k+h+j],tw[h-1+j]);a[k+j]=fa(u,v);a[k+h+j]=fs(u,v);}}
    INC(ntt_add,n);INC(ntt_mul,n/2-n/(2*h));
}
static void expand(const Plan *p,const F *in,size_t n,F *out,F **snap,unsigned ns){size_t m=4*n;
    #pragma omp parallel for schedule(static)
    for(int c=0;c<4;c++){F *a=out+(size_t)c*m;const F *x=in+(size_t)c*n;for(size_t i=0;i<m;i++)a[i]=x[i/4];
        for(unsigned d=1;d<=ns;d++)if((m>>(4*d))==4)memcpy(snap[d-1]+(size_t)c*m,a,m*sizeof(F));
        for(size_t h=4;h<m;h*=2){dit_stage(a,m,h,p->fw);for(unsigned d=1;d<=ns;d++)if((m>>(4*d))==2*h)memcpy(snap[d-1]+(size_t)c*m,a,m*sizeof(F));}
    }
}
/* The same residue-block convention for coefficient folds and DIT snapshots.
 * For matrix methods, precompute the wrapped scalar coefficients once. */
static void fold(const F *in,size_t n,F *out,E challenge,int mode){assert(n>=16&&n%16==0);size_t m=n/16;E powers[16]={{{ONE,0,0,0}}};F weights[16][4][4]={0};size_t off[16];F beta=enc(P-11);
    for(int r=0;r<16;r++){off[r]=bitrev((size_t)r,4)*m;if(r) powers[r]=emul(powers[r-1],challenge);}
    if(mode){for(int r=1;r<16;r++){F w[4],v[4]={0};for(int c=0;c<4;c++){w[c]=powers[r].x[c];if(c)v[c]=fm(beta,w[c]);}if(mode>=2){for(int c=0;c<4;c++){w[c]=dec(w[c]);if(c)v[c]=dec(v[c]);}INC(weight_decode,7);}
        for(int c=0;c<4;c++)for(int d=0;d<4;d++)weights[r][c][d]=c>=d?w[c-d]:v[c-d+4];}}
    INC(fold_points,m);
    #pragma omp parallel for schedule(static)
    for(size_t j=0;j<m;j++){
        if(mode==0){E s;for(int c=0;c<4;c++)s.x[c]=in[(size_t)c*n+j];for(int r=1;r<16;r++){E v;for(int c=0;c<4;c++)v.x[c]=in[(size_t)c*n+off[r]+j];s=eadd(s,emul(powers[r],v));}for(int c=0;c<4;c++)out[(size_t)c*m+j]=s.x[c];}
        else if(mode==1){F a[4];for(int c=0;c<4;c++)a[c]=in[(size_t)c*n+j];for(int r=1;r<16;r++){F x[4];for(int d=0;d<4;d++)x[d]=in[(size_t)d*n+off[r]+j];for(int c=0;c<4;c++)for(int d=0;d<4;d++)a[c]=fa(a[c],fm(weights[r][c][d],x[d]));}for(int c=0;c<4;c++)out[(size_t)c*m+j]=a[c];}
        else if(mode==2){uint64_t a[4];for(int c=0;c<4;c++)a[c]=in[(size_t)c*n+j];for(int r=1;r<16;r++){uint64_t x[4];for(int d=0;d<4;d++)x[d]=in[(size_t)d*n+off[r]+j];for(int c=0;c<4;c++){const F *w=weights[r][c];a[c]=(a[c]+x[0]*w[0]+x[1]*w[1]+x[2]*w[2]+x[3]*w[3])%P;}}for(int c=0;c<4;c++)out[(size_t)c*m+j]=(F)a[c];INC(wide_products,240);INC(wide_adds,240);INC(wide_mods,60);}
        else {__uint128_t a[4];for(int c=0;c<4;c++)a[c]=in[(size_t)c*n+j];for(int r=1;r<16;r++){uint64_t x[4];for(int d=0;d<4;d++)x[d]=in[(size_t)d*n+off[r]+j];for(int c=0;c<4;c++){const F *w=weights[r][c];a[c]+=(x[0]*w[0]+x[1]*w[1]+x[2]*w[2]+x[3]*w[3]);}}
            for(int c=0;c<4;c++){uint64_t lo=(uint64_t)a[c],hi=(uint64_t)(a[c]>>64);assert(hi<=13);out[(size_t)c*m+j]=(F)((lo%P+hi*R2)%P);}INC(wide_products,244);INC(wide_adds,244);INC(wide_mods,8);}
    }
}

typedef struct{F *eval[MAX_ROUNDS],*end,*work[2],*snap[MAX_ROUNDS],*tmp;} Buffers;
static Buffers buffers(const Plan *p,int checkpoint){Buffers b={0};size_t m=p->domain;for(unsigned i=0;i<p->rounds;i++){b.eval[i]=alloc(4*m);m/=16;}b.end=alloc(4*p->end);b.work[0]=alloc(4*p->n);b.work[1]=alloc(4*p->n);if(checkpoint){for(unsigned i=0;i<p->rounds;i++)b.snap[i]=alloc(4*p->domain);b.tmp=alloc(p->domain/4);}return b;}
static void buffers_free(const Plan *p,Buffers *b){for(unsigned i=0;i<p->rounds;i++){free(b->eval[i]);free(b->snap[i]);}free(b->end);free(b->work[0]);free(b->work[1]);free(b->tmp);}
/* Recover bit-reversed coefficients from the subgroup lane of the
 * next evaluation array. This does not interpolate the other 3 cosets. */
static void recover(const Plan *p,const F *eval,size_t n,F *coeff){
    F inv=fpow(enc((F)n),P-2);
    #pragma omp parallel for schedule(static)
    for(int c=0;c<4;c++){
        F *a=coeff+(size_t)c*n;
        for(size_t j=0;j<n;j++)a[j]=eval[(size_t)c*4*n+4*j];
        for(size_t h=n/2;h;h/=2){
            for(size_t k=0;k<n;k+=2*h){F x=a[k],y=a[k+h];a[k]=fa(x,y);a[k+h]=fs(x,y);
                for(size_t j=1;j<h;j++){F u=a[k+j],v=a[k+h+j];a[k+j]=fa(u,v);a[k+h+j]=fm(fs(u,v),p->iv[h-1+j]);}}
            INC(ntt_add,n);INC(ntt_mul,n/2-n/(2*h));
        }
        for(size_t j=0;j<n;j++)a[j]=fm(a[j],inv);
    }
}
static void pipeline(const Plan *p,const F *input,const E *ch,Buffers *b,int method){size_t n=p->n,m=p->domain;
    if(method>=6){
        const F *src=input;
        for(unsigned i=0;i<p->rounds;i++){
            F *dst=b->work[i%2];
            if(i+1<p->rounds && i%2==0){
                expand(p,src,n,b->eval[i],b->snap,1);
                fold(b->snap[0],4*n,b->eval[i+1],ch[i],3);
                if(method==6)recover(p,b->eval[i+1],n/16,dst);
                else fold(src,n,dst,ch[i],3);
            } else {
                if(i%2==0)expand(p,src,n,b->eval[i],NULL,0);
                fold(src,n,dst,ch[i],3);
            }
            src=dst;n/=16;
        }
        for(int c=0;c<4;c++){memcpy(b->end+(size_t)c*n,src+(size_t)c*n,n*sizeof(F));permute(b->end+(size_t)c*n,n);}
    } else if(method!=4){const F *src=input;for(unsigned i=0;i<p->rounds;i++){expand(p,src,n,b->eval[i],NULL,0);F *dst=b->work[i%2];fold(src,n,dst,ch[i],method==5?3:method);src=dst;n/=16;}for(int c=0;c<4;c++){memcpy(b->end+(size_t)c*n,src+(size_t)c*n,n*sizeof(F));permute(b->end+(size_t)c*n,n);}}
    else {expand(p,input,n,b->eval[0],b->snap,p->rounds);for(unsigned i=0;i<p->rounds;i++){for(unsigned d=i;d<p->rounds;d++){fold(b->snap[d],m,b->tmp,ch[i],3);memcpy(b->snap[d],b->tmp,m/4*sizeof(F));}m/=16;if(i+1<p->rounds)memcpy(b->eval[i+1],b->snap[i],4*m*sizeof(F));}
        /* The final proof sends coefficients, not evaluations. Recover all,
         * and verify that the high coefficients are actually zero. */
        F inv=fpow(enc((F)m),P-2);
        #pragma omp parallel for schedule(static)
        for(int c=0;c<4;c++){F *a=b->snap[p->rounds-1]+(size_t)c*m;permute(a,m);for(size_t h=1;h<m;h*=2)dit_stage(a,m,h,p->iv);for(size_t j=0;j<m;j++){F t=fm(a[j],inv);if(j<p->end)b->end[(size_t)c*p->end+j]=t;else assert(t==0);}}
    }
}
static void compare(const Plan *p,const Buffers *a,const Buffers *b){size_t m=p->domain;for(unsigned r=0;r<p->rounds;r++){assert(!memcmp(a->eval[r],b->eval[r],4*m*sizeof(F)));m/=16;}assert(!memcmp(a->end,b->end,4*p->end*sizeof(F)));}
static void poison(const Plan *p,Buffers *b){size_t m=p->domain;for(unsigned r=0;r<p->rounds;r++){memset(b->eval[r],255,4*m*sizeof(F));m/=16;}memset(b->end,255,4*p->end*sizeof(F));}
/* Independent dense DFT and natural-coefficient fold for small shapes. */
static void dense_oracle(const Plan *p,const F *input,const E *ch,const Buffers *got){size_t n=p->n;E *a=malloc(n*sizeof(E)),*b=malloc(n*sizeof(E));assert(a&&b);for(size_t i=0;i<n;i++)for(int c=0;c<4;c++)a[i].x[c]=input[(size_t)c*n+bitrev(i,lg(n))];for(unsigned t=0;t<p->rounds;t++){size_t m=4*n;F w=root(m),q=ONE;for(size_t j=0;j<m;j++){F power=ONE;E s={{0,0,0,0}};for(size_t i=0;i<n;i++){for(int c=0;c<4;c++)s.x[c]=fa(s.x[c],fm(a[i].x[c],power));power=fm(power,q);}for(int c=0;c<4;c++)assert(s.x[c]==got->eval[t][(size_t)c*m+j]);q=fm(q,w);}E pow[16]={{{ONE,0,0,0}}};for(int r=1;r<16;r++)pow[r]=eoracle(pow[r-1],ch[t]);for(size_t i=0;i<n/16;i++){E s={{0,0,0,0}};for(int r=0;r<16;r++)s=eadd(s,eoracle(a[i*16+r],pow[r]));b[i]=s;}n/=16;E *tmp=a;a=b;b=tmp;}for(size_t i=0;i<n;i++)for(int c=0;c<4;c++)assert(got->end[(size_t)c*n+i]==a[i].x[c]);free(a);free(b);}
static unsigned small(void){unsigned tests=0;assert(enc(1)==ONE && fm(ONE,ONE)==ONE && enc(P-1)==P-ONE);assert(((__uint128_t)4*(P-1)*(P-1)+P-1)<=UINT64_MAX);assert(((__uint128_t)60*(P-1)*(P-1)+P-1)>>64==13);assert(((UINT64_C(1)<<32)%P)*((UINT64_C(1)<<32)%P)%P==R2);
    for(unsigned k=4;k<=8;k++){size_t n=(size_t)1<<k;Plan p=plan(n,n>=256?1:n/16);Buffers ref=buffers(&p,0),b=buffers(&p,1);F *input=alloc(4*n);unsigned cases=k==4?4*(unsigned)n+5:5;for(unsigned z=0;z<cases;z++){E ch[MAX_ROUNDS];for(unsigned r=0;r<p.rounds;r++){for(int c=0;c<4;c++)ch[r].x[c]=random_raw();if(z==0)ch[r]=(E){{0,0,0,0}};if(z==1)ch[r]=(E){{ONE,0,0,0}};if(z==2)ch[r]=(E){{P-ONE,0,0,0}};if(z==3)ch[r]=(E){{P-1,P-1,P-1,P-1}};}
        for(size_t i=0;i<4*n;i++){input[i]=z>=5?(i==z-5?ONE:0):(z==3?P-1:random_raw());}pipeline(&p,input,ch,&ref,0);dense_oracle(&p,input,ch,&ref);for(int mode=1;mode<METHODS;mode++){poison(&p,&b);pipeline(&p,input,ch,&b,mode);compare(&p,&ref,&b);}tests++;}free(input);buffers_free(&p,&ref);buffers_free(&p,&b);plan_free(&p);}
    return tests;
}
static double now(void){struct timespec t;assert(!clock_gettime(CLOCK_MONOTONIC,&t));return (double)t.tv_sec+1e-9*t.tv_nsec;}
#ifdef COUNT_OPS
static void print_count(void){printf("{\"add_sub\":%"PRIu64",\"mont_mul\":%"PRIu64",\"weight_decode\":%"PRIu64",\"wide_products\":%"PRIu64",\"wide_adds\":%"PRIu64",\"wide_mods\":%"PRIu64",\"fold_points\":%"PRIu64",\"ntt_add\":%"PRIu64",\"ntt_mul\":%"PRIu64"}",count.add,count.mul,count.weight_decode,count.wide_products,count.wide_adds,count.wide_mods,count.fold_points,count.ntt_add,count.ntt_mul);}
#endif
int main(int argc,char **argv){assert(argc==5);int rotation=atoi(argv[1]),reps=atoi(argv[2]),threads=atoi(argv[3]),large=atoi(argv[4]);assert(rotation>=0&&rotation<METHODS&&reps>=1&&reps<=9&&threads>=1&&threads<=4&&(large==0||large==1));
#ifdef COUNT_OPS
    assert(threads==1);
#endif
    omp_set_dynamic(0);omp_set_num_threads(1);unsigned checks=small();omp_set_num_threads(threads);printf("{\"schema\":1,\"rotation\":%d,\"reps\":%d,\"threads\":%d,\"small_cases\":%u,\"cases\":[",rotation,reps,threads,checks);
    for(int shape=0;shape<(large?3:2);shape++){size_t n=(size_t)1<<(shape==0?13:shape==1?16:18);Plan p=plan(n,256);F *input=alloc(4*n);E ch[MAX_ROUNDS];rng=20261205;for(size_t i=0;i<4*n;i++)input[i]=random_raw();for(unsigned r=0;r<p.rounds;r++)for(int c=0;c<4;c++)ch[r].x[c]=random_raw();Buffers ref=buffers(&p,0),b=buffers(&p,1);pipeline(&p,input,ch,&ref,0);for(int mode=0;mode<METHODS;mode++){pipeline(&p,input,ch,&b,mode);compare(&p,&ref,&b);}double times[METHODS][9]={{0}};Count counts[METHODS];
#ifdef COUNT_OPS
        (void)times;
#else
        (void)counts;
#endif

        for(int s=0;s<reps;s++)for(int k=0;k<METHODS;k++){int method=(k+s+rotation)%METHODS;poison(&p,&b);memset(&count,0,sizeof(count));double start=now();pipeline(&p,input,ch,&b,method);double elapsed=now()-start;compare(&p,&ref,&b);times[method][s]=elapsed;counts[method]=count;}
        printf("%s{\"n\":%zu,\"rounds\":%u,\"end\":%zu,\"methods\":[",shape?",":"",n,p.rounds,p.end);for(int mode=0;mode<METHODS;mode++){printf("%s{\"name\":\"%s\",\"exact\":true,",mode?",":"",names[mode]);
#ifdef COUNT_OPS
            printf("\"counts\":");count=counts[mode];print_count();
#else
            printf("\"seconds\":[");for(int s=0;s<reps;s++)printf("%s%.9f",s?",":"",times[mode][s]);printf("]");
#endif
            printf("}");}printf("]");
#ifndef COUNT_OPS
        /* Separate first-fold timing, with the same input, challenge and output.
         * All coefficients are compared after each individual timed call. */
        size_t fold_len=n/4;F *fold_ref=alloc(fold_len),*fold_out=alloc(fold_len);
        fold(input,n,fold_ref,ch[0],0);double ft[5][9]={{0}};
        for(int method=0;method<5;method++){fold(input,n,fold_out,ch[0],method==4?3:method);assert(!memcmp(fold_ref,fold_out,fold_len*sizeof(F)));}
        for(int s=0;s<reps;s++)for(int k=0;k<5;k++){int method=(k+s+rotation)%5;memset(fold_out,255,fold_len*sizeof(F));double start=now();fold(input,n,fold_out,ch[0],method==4?3:method);ft[method][s]=now()-start;assert(!memcmp(fold_ref,fold_out,fold_len*sizeof(F)));}
        printf(",\"fold_only\":[");for(int method=0;method<5;method++){printf("%s{\"name\":\"%s\",\"exact\":true,\"seconds\":[",method?",":"",names[method==4?5:method]);for(int s=0;s<reps;s++)printf("%s%.9f",s?",":"",ft[method][s]);printf("]}");}printf("]");free(fold_ref);free(fold_out);
#endif
        printf("}");fflush(stdout);free(input);buffers_free(&p,&ref);buffers_free(&p,&b);plan_free(&p);}
    printf("]}\n");return 0;
}
