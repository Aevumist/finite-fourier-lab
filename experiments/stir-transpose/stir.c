// Standalone exact STIR weight absorption; no proof or transcript changes.
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define P UINT32_C(2130706433)
#define LANES 5
#define MAXLOG 24

typedef struct { uint32_t a[LANES]; } Vec;
typedef struct { uint32_t index; Vec c; } Query;
typedef struct { uint64_t add, mul, neg, copy; } Count;
typedef struct { unsigned k, nlog; size_t d,n,cap; uint32_t root,*tw[MAXLOG+1]; Vec *scratch; } Plan;
static int counting;
static Count ct;
static uint32_t add(uint32_t a,uint32_t b){uint32_t x=a+b;return x>=P?x-P:x;}
static uint32_t sub(uint32_t a,uint32_t b){return a>=b?a-b:a+P-b;}
static uint32_t mul(uint32_t a,uint32_t b){return (uint64_t)a*b%P;}
static uint32_t power(uint32_t a,uint32_t e){uint32_t r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
static uint32_t root_for(unsigned k){for(uint32_t g=2;g<P;g++){uint32_t w=power(g,(P-1)>>k);if(power(w,1u<<(k-1))==P-1)return w;}abort();}
static Vec plus(Vec x,Vec y){if(counting)ct.add+=LANES;for(unsigned j=0;j<LANES;j++)x.a[j]=add(x.a[j],y.a[j]);return x;}
static Vec minus(Vec x,Vec y){if(counting)ct.add+=LANES;for(unsigned j=0;j<LANES;j++)x.a[j]=sub(x.a[j],y.a[j]);return x;}
static Vec scale(Vec x,uint32_t w){if(w==1)return x;if(counting)ct.mul+=LANES;for(unsigned j=0;j<LANES;j++)x.a[j]=mul(x.a[j],w);return x;}
static Vec neg(Vec x){if(counting)ct.neg+=LANES;for(unsigned j=0;j<LANES;j++)x.a[j]=sub(0,x.a[j]);return x;}
static unsigned rev(unsigned x,unsigned k){unsigned r=0;for(unsigned i=0;i<k;i++){r=(r<<1)|(x&1);x>>=1;}return r;}
static size_t min(size_t a,size_t b){return a<b?a:b;}
static void *alloc(size_t n,size_t size){void *p=calloc(n,size);if(!p){fputs("allocation failed\n",stderr);abort();}return p;}
static Plan plan(unsigned k,unsigned nlog,uint32_t root){
 assert(k>=1&&k<=MAXLOG&&nlog<=k);Plan p={.k=k,.nlog=nlog,.d=1ul<<k,.n=1ul<<nlog,.root=root};
 assert(power(root,(uint32_t)p.d)==1&&power(root,(uint32_t)p.d/2)==P-1);
 for(unsigned i=1;i<=k;i++){size_t l=min(p.n,1ul<<(i-1));p.tw[i]=alloc(l,sizeof(uint32_t));p.tw[i][0]=1;uint32_t w=power(root,1u<<(k-i));for(size_t j=1;j<l;j++)p.tw[i][j]=mul(p.tw[i][j-1],w);p.cap+=l;}
 p.scratch=alloc(p.cap,sizeof(Vec));return p;
}
static void destroy(Plan *p){for(unsigned i=1;i<=p->k;i++)free(p->tw[i]);free(p->scratch);}
static int cmp(const void *a,const void *b){uint32_t x=((const Query*)a)->index,y=((const Query*)b)->index;return (x>y)-(x<y);}
static size_t prepare(Query *out,const Query *in,size_t q,const Plan *p){
 for(size_t i=0;i<q;i++){assert(in[i].index<p->d);out[i]=in[i];out[i].index=rev(in[i].index,p->k);}qsort(out,q,sizeof(Query),cmp);
 size_t n=0;for(size_t i=0;i<q;i++){if(n&&out[n-1].index==out[i].index)out[n-1].c=plus(out[n-1].c,out[i].c);else out[n++]=out[i];}return n;
}
// DIT recursion restricted to a prefix of the natural-order output. At each
// node the sorted, bit-reversed inputs divide into even and odd frequencies.
// A missing child is structurally zero; its arithmetic is never executed.
// Caller owns output length l. Scratch along any path <= sum min(N,2^(k-1)).
static void sparse_node(const Plan *p,const Query *q,size_t count,unsigned k,size_t l,Vec *out,Vec *scratch){
 assert(count>0&&l>0&&l<=(1ul<<k));if(k==0){assert(count==1&&l==1);*out=q[0].c;if(counting)ct.copy+=LANES;return;}
 size_t h=1ul<<(k-1),c=min(l,h),mid=0;while(mid<count&&!(q[mid].index&h))mid++;
 const uint32_t *tw=p->tw[k];
 if(mid==count){sparse_node(p,q,count,k-1,c,out,scratch);if(l>h){memcpy(out+h,out,(l-h)*sizeof(Vec));if(counting)ct.copy+=(l-h)*LANES;}return;}
 if(mid==0){sparse_node(p,q,count,k-1,c,out,scratch);for(size_t i=0;i<c;i++){Vec t=scale(out[i],tw[i]);out[i]=t;if(i+h<l)out[i+h]=neg(t);}return;}
 sparse_node(p,q,mid,k-1,c,out,scratch+c);
 sparse_node(p,q+mid,count-mid,k-1,c,scratch,scratch+c);
 for(size_t i=0;i<c;i++){Vec u=out[i],t=scale(scratch[i],tw[i]);out[i]=plus(u,t);if(i+h<l)out[i+h]=minus(u,t);}
}
static void sparse(const Plan *p,const Query *q,size_t count,Vec *out){
 if(count==0)return;
 Query *a=alloc(count,sizeof(Query));Vec *x=alloc(p->n,sizeof(Vec));size_t m=prepare(a,q,count,p);sparse_node(p,a,m,p->k,p->n,x,p->scratch);
 for(size_t i=0;i<p->n;i++) { out[i]=plus(out[i],x[i]); }
 free(x);free(a);
}
// Strong direct comparator: a base-field geometric recurrence for each
// extension-coordinate vector, without building any extension-field tables.
static void direct(const Plan *p,const Query *q,size_t count,Vec *out){
 for(size_t t=0;t<count;t++){uint32_t r=power(p->root,q[t].index);Vec a=q[t].c;for(size_t i=0;i<p->n;i++){out[i]=plus(out[i],a);if(i+1<p->n)a=scale(a,r);}}
}
// Dense radix-2 DIT control, using the same modular operations and cached
// twiddles. The last stages retain only the requested prefix of each block.
static void dense(const Plan *p,const Query *q,size_t count,Vec *out){
 Vec *x=alloc(p->d,sizeof(Vec));for(size_t i=0;i<count;i++){unsigned j=rev(q[i].index,p->k);x[j]=plus(x[j],q[i].c);}
 for(unsigned k=1;k<=p->k;k++){size_t s=1ul<<k,h=s/2,c=min(p->n,h);for(size_t b=0;b<p->d;b+=s)for(size_t j=0;j<c;j++){Vec u=x[b+j],t=scale(x[b+h+j],p->tw[k][j]);x[b+j]=plus(u,t);if(h+j<p->n)x[b+h+j]=minus(u,t);}}
 for(size_t i=0;i<p->n;i++) { out[i]=plus(out[i],x[i]); }
 free(x);
}
static uint64_t rng;
static uint32_t next(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return (uint32_t)(rng>>16);}
static double now(void){struct timespec t;assert(clock_gettime(CLOCK_MONOTONIC,&t)==0);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t digest(const Vec *v,size_t n){uint64_t h=UINT64_C(1469598103934665603);for(size_t i=0;i<n;i++)for(unsigned j=0;j<LANES;j++){h^=v[i].a[j];h*=UINT64_C(1099511628211);}return h;}
static void oracle(const Plan *p,const Query *q,size_t count,const Vec *initial,const Vec *out){
 for(size_t i=0;i<p->n;i++){Vec want=initial[i];for(size_t j=0;j<count;j++){uint32_t w=power(p->root,(uint64_t)i*q[j].index%p->d);want=plus(want,scale(q[j].c,w));}assert(memcmp(&want,out+i,sizeof(Vec))==0);}
}
static void fixture(const Plan *p,Query *q,size_t count,Vec *init,int pattern,uint64_t seed){rng=seed;for(size_t i=0;i<count;i++){q[i].index=next()%p->d;if(pattern==1)q[i].index=(i%3==0)?0:q[i].index;if(pattern==2)q[i].index=(q[i].index&~7u)|(i%2);if(pattern==3)q[i].index=p->d-1;for(unsigned j=0;j<LANES;j++)q[i].c.a[j]=next()%P;}for(size_t i=0;i<p->n;i++)for(unsigned j=0;j<LANES;j++)init[i].a[j]=next()%P;}
typedef void (*Fn)(const Plan*,const Query*,size_t,Vec*);
static void check(unsigned k,unsigned nlog,size_t count,int pattern,uint64_t seed){Plan p=plan(k,nlog,root_for(k));Query *q=alloc(count+1,sizeof(Query));Vec *init=alloc(p.n,sizeof(Vec)),*a=alloc(p.n,sizeof(Vec)),*b=alloc(p.n,sizeof(Vec));fixture(&p,q,count,init,pattern,seed);memcpy(a,init,p.n*sizeof(Vec));memcpy(b,init,p.n*sizeof(Vec));sparse(&p,q,count,a);dense(&p,q,count,b);assert(memcmp(a,b,p.n*sizeof(Vec))==0);oracle(&p,q,count,init,a);free(q);free(init);free(a);free(b);destroy(&p);}
static void tests(void){unsigned cases=0;for(unsigned k=1;k<=8;k++)for(unsigned n=0;n<=k;n++)for(unsigned pat=0;pat<4;pat++)for(unsigned q=0;q<4;q++){check(k,n,(size_t[]){0,1,7,32}[q],pat,12345+cases);cases++;}printf("{\"oracle_cases\":%u}\n",cases);}
static void run(unsigned k,unsigned nlog,size_t count,unsigned reps,uint64_t seed,int pattern){
 double t=now();Plan p=plan(k,nlog,root_for(k));double setup=now()-t;Query *q=alloc(count+1,sizeof(Query));Vec *init=alloc(p.n,sizeof(Vec)),*ref=alloc(p.n,sizeof(Vec)),*out=alloc(p.n,sizeof(Vec));fixture(&p,q,count,init,pattern,seed);memcpy(ref,init,p.n*sizeof(Vec));direct(&p,q,count,ref);
 Fn f[]={direct,dense,sparse};const char *names[]={"direct","dense","sparse"};
 // Per-process rotation of timing order, same input; all complete outputs
 // compared, including the pre-existing nonzero weight.
 for(unsigned r=0;r<reps;r++)for(unsigned jj=0;jj<3;jj++){unsigned j=(jj+r+(unsigned)seed)%3;memcpy(out,init,p.n*sizeof(Vec));t=now();f[j](&p,q,count,out);double sec=now()-t;assert(memcmp(out,ref,p.n*sizeof(Vec))==0);printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"pattern\":%d,\"rep\":%u,\"method\":\"%s\",\"seconds\":%.9f,\"plan_seconds\":%.9f,\"digest\":\"%016"PRIx64"\"}\n",k,nlog,count,seed,pattern,r,names[j],sec,setup,digest(out,p.n));}
 for(unsigned j=0;j<3;j++){memcpy(out,init,p.n*sizeof(Vec));ct=(Count){0};counting=1;f[j](&p,q,count,out);counting=0;assert(memcmp(out,ref,p.n*sizeof(Vec))==0);printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"pattern\":%d,\"method\":\"%s\",\"add_sub\":%"PRIu64",\"mul\":%"PRIu64",\"neg\":%"PRIu64",\"explicit_copy\":%"PRIu64"}\n",k,nlog,count,seed,pattern,names[j],ct.add,ct.mul,ct.neg,ct.copy);}
 free(q);free(init);free(ref);free(out);destroy(&p);
}
int main(int argc,char **argv){if(argc==2&&!strcmp(argv[1],"test")){tests();return 0;}if(argc!=7){fprintf(stderr,"usage: stir k nlog queries reps seed pattern | test\n");return 2;}run(atoi(argv[1]),atoi(argv[2]),strtoul(argv[3],0,10),atoi(argv[4]),strtoull(argv[5],0,10),atoi(argv[6]));return 0;}
