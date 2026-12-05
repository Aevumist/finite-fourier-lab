// Short-residual Newton lifting for transposed sparse multipoint evaluation.
#define SERIES_MAIN series_main
#include "series.c"
#undef SERIES_MAIN
#include "overlap.h"

typedef void (*ConvFn)(const uint32_t *,size_t,const uint32_t *,size_t,size_t,uint32_t *);

// D R_n = 1 mod z^n; E=(D R_n-1)/z^n has degree <deg(D).
// R_{2n}=R_n-z^n (R_n E mod z^n). Only the short residual is needed.
static uint32_t *short_inverse(const uint32_t *d,size_t dcap,size_t target,ConvFn conv){
 uint32_t *inv=alloc(target,sizeof(uint32_t));inv[0]=1;
 for(size_t n=1;n<target;n*=2){
  size_t width=min(dcap-1,n);if(!width)continue;
  uint32_t *err=alloc(width,sizeof(uint32_t));
  for(size_t i=0;i<width;i++){
   uint32_t sum=0;size_t lo=i+1,hi=min(dcap-1,n+i);
   for(size_t j=lo;j<=hi;j++)sum=ac(sum,mc(d[j],inv[n+i-j]));
   err[i]=sub(0,sum);if(counting)ct.neg++;
  }
  conv(inv,n,err,width,1,inv+n);free(err);
 }
 return inv;
}
static void newton_generic(const Plan *p,const Query *q,size_t count,Vec *out,ConvFn conv){
 if(count==0)return;
 size_t pn=min(count,p->n),dcap=min(count+1,p->n);uint32_t *d=alloc(dcap,sizeof(uint32_t));denominator(p,q,count,0,d,dcap);
 // Numerator P(z)=(Q_0(z) S(z)) mod z^count. First count sequence
 // values suffice, even when query indices coincide or coefficients vanish.
 Vec *head=alloc(pn,sizeof(Vec));for(size_t j=0;j<count;j++){Vec a=q[j].c;uint32_t r=power(p->root,q[j].index);for(size_t i=0;i<pn;i++){head[i]=plus(head[i],a);if(i+1<pn)a=scale(a,r);}}
 uint32_t *num=alloc(pn*LANES,sizeof(uint32_t));for(unsigned lane=0;lane<LANES;lane++)for(size_t i=0;i<pn;i++)for(size_t j=0;j<=i;j++)num[lane*pn+i]=ac(num[lane*pn+i],mc(head[i-j].a[lane],d[j]));free(head);
 size_t n=p->n;uint32_t *inv=short_inverse(d,dcap,n,conv);
 // The five coordinate polynomials share one scalar reciprocal and each
 // block transform of that reciprocal. No extension multiplication needed.
 uint32_t *tmp=alloc(n*LANES,sizeof(uint32_t));conv(inv,n,num,pn,LANES,tmp);for(size_t i=0;i<n;i++)for(unsigned j=0;j<LANES;j++)out[i].a[j]=ac(out[i].a[j],tmp[j*n+i]);free(tmp);free(inv);free(num);free(d);
}
static void short_newton(const Plan *p,const Query *q,size_t count,Vec *out){newton_generic(p,q,count,out,conv_many);}
static Count conv_ops;
static size_t conv_calls;
static void measured_save(const uint32_t *in,size_t n,const uint32_t *f,size_t w,size_t nf,uint32_t *out){
 Count before=ct;conv_save(in,n,f,w,nf,out);
 if(counting){conv_calls++;conv_ops.add+=ct.add-before.add;conv_ops.mul+=ct.mul-before.mul;conv_ops.neg+=ct.neg-before.neg;}
}
static void saved_newton(const Plan *p,const Query *q,size_t count,Vec *out){newton_generic(p,q,count,out,measured_save);}
static void test_newton(void){unsigned cases=0;for(unsigned k=1;k<=8;k++)for(unsigned n=0;n<=k;n++)for(unsigned pat=0;pat<4;pat++)for(unsigned qn=0;qn<4;qn++){size_t count=(size_t[]){0,1,7,32}[qn];Plan p=plan(k,n,root_for(k));Query *q=alloc(count+1,sizeof(Query));Vec *init=alloc(p.n,sizeof(Vec)),*a=alloc(p.n,sizeof(Vec));fixture(&p,q,count,init,pat,12345+cases);memcpy(a,init,p.n*sizeof(Vec));short_newton(&p,q,count,a);oracle(&p,q,count,init,a);memcpy(a,init,p.n*sizeof(Vec));saved_newton(&p,q,count,a);oracle(&p,q,count,init,a);free(q);free(init);free(a);destroy(&p);cases++;}printf("{\"newton_oracle_cases\":%u}\n",cases);}
static void run_newton(unsigned k,unsigned nlog,size_t count,unsigned reps,uint64_t seed,int pattern){
 Plan p=plan(k,nlog,root_for(k));Query *q=alloc(count+1,sizeof(Query));Vec *init=alloc(p.n,sizeof(Vec)),*ref=alloc(p.n,sizeof(Vec)),*out=alloc(p.n,sizeof(Vec));fixture(&p,q,count,init,pattern,seed);memcpy(ref,init,p.n*sizeof(Vec));direct(&p,q,count,ref);Fn f[]={direct,sparse,series,short_newton,saved_newton,sparse,saved_newton};const char *names[]={"direct","sparse","series","short_newton","saved_newton","sparse_aa","saved_aa"};
 for(unsigned r=0;r<reps;r++)for(unsigned jj=0;jj<7;jj++){unsigned j=(jj+r+(unsigned)seed)%7;memcpy(out,init,p.n*sizeof(Vec));double t=now();f[j](&p,q,count,out);double sec=now()-t;assert(memcmp(out,ref,p.n*sizeof(Vec))==0);printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"rep\":%u,\"method\":\"%s\",\"seconds\":%.9f,\"digest\":\"%016"PRIx64"\"}\n",k,nlog,count,seed,r,names[j],sec,digest(out,p.n));}
 for(unsigned j=0;j<5;j++){memcpy(out,init,p.n*sizeof(Vec));ct=(Count){0};conv_ops=(Count){0};conv_calls=0;counting=1;f[j](&p,q,count,out);counting=0;assert(memcmp(out,ref,p.n*sizeof(Vec))==0);printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"method\":\"%s\",\"add_sub\":%"PRIu64",\"mul\":%"PRIu64",\"neg\":%"PRIu64"}\n",k,nlog,count,seed,names[j],ct.add,ct.mul,ct.neg);if(j==4)printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"conv_calls\":%zu,\"conv_add_sub\":%"PRIu64",\"conv_mul\":%"PRIu64",\"conv_neg\":%"PRIu64"}\n",k,nlog,count,seed,conv_calls,conv_ops.add,conv_ops.mul,conv_ops.neg);}free(q);free(init);free(ref);free(out);destroy(&p);
}
int main(int argc,char **argv){if(argc==2&&!strcmp(argv[1],"test")){test_newton();return 0;}if(argc!=7)return 2;run_newton(atoi(argv[1]),atoi(argv[2]),strtoul(argv[3],0,10),atoi(argv[4]),strtoull(argv[5],0,10),atoi(argv[6]));return 0;}
