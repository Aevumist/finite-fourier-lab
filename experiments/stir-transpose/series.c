// Rational-series alternative to the sparse Fourier weight transform.
// Uses common-denominator decimation and shared short fixed convolutions.
#define main stir_main
#include "stir.c"
#undef main

static uint32_t ac(uint32_t a,uint32_t b){if(counting)ct.add++;return add(a,b);}
static uint32_t sc(uint32_t a,uint32_t b){if(counting)ct.add++;return sub(a,b);}
static uint32_t mc(uint32_t a,uint32_t b){if(b==1)return a;if(counting)ct.mul++;return mul(a,b);}
static unsigned logceil(size_t n){unsigned k=0;while((1ul<<k)<n)k++;return k;}
typedef struct {size_t n;unsigned k;uint32_t *rev,*fw,*bw,inv;} FFT;
static FFT fft_plan(unsigned k){
 FFT f={.n=1ul<<k,.k=k};uint32_t root=root_for(k),back=power(root,P-2);f.inv=power((uint32_t)f.n,P-2);
 f.rev=alloc(f.n,sizeof(uint32_t));f.fw=alloc(f.n/2,sizeof(uint32_t));f.bw=alloc(f.n/2,sizeof(uint32_t));f.fw[0]=f.bw[0]=1;
 for(size_t i=0;i<f.n;i++)f.rev[i]=rev((unsigned)i,k);
 for(size_t i=1;i<f.n/2;i++){f.fw[i]=mc(f.fw[i-1],root);f.bw[i]=mc(f.bw[i-1],back);}return f;
}
static void fft_free(FFT *f){free(f->rev);free(f->fw);free(f->bw);}
static void fft(const FFT *f,uint32_t *x,int inverse){
 const uint32_t *t=inverse?f->bw:f->fw;for(size_t i=0;i<f->n;i++)if(i<f->rev[i]){uint32_t tmp=x[i];x[i]=x[f->rev[i]];x[f->rev[i]]=tmp;}
 for(size_t s=2;s<=f->n;s*=2){size_t h=s/2,stride=f->n/s;for(size_t i=0;i<f->n;i+=s)for(size_t j=0;j<h;j++){uint32_t a=x[i+j],b=mc(x[i+h+j],t[j*stride]);x[i+j]=ac(a,b);x[i+h+j]=sc(a,b);}}
 if(inverse)for(size_t i=0;i<f->n;i++)x[i]=mc(x[i],f->inv);
}
// Truncated convolution with F fixed filters, all of length <= width (zero
// extension permitted). Shares the block input transform across filters.
static void conv_many(const uint32_t *in,size_t n,const uint32_t *filters,size_t width,size_t F,uint32_t *out){
 assert(n>0&&width>0&&width<=n);memset(out,0,n*F*sizeof(uint32_t));
 if(n<=128||width<=3){for(size_t f=0;f<F;f++)for(size_t i=0;i<n;i++){uint32_t x=0;for(size_t j=0;j<min(width,i+1);j++)x=ac(x,mc(in[i-j],filters[f*width+j]));out[f*n+i]=x;}return;}
 unsigned k=logceil(min(n+width-1,4*width));FFT plan=fft_plan(k);size_t L=plan.n,B=L-width+1;
 uint32_t *H=alloc(F*L,sizeof(uint32_t)),*X=alloc(L,sizeof(uint32_t)),*Y=alloc(L,sizeof(uint32_t));
 for(size_t f=0;f<F;f++){memcpy(H+f*L,filters+f*width,width*sizeof(uint32_t));fft(&plan,H+f*L,0);}
 for(size_t b=0;b<n;b+=B){size_t take=min(B,n-b);memset(X,0,L*sizeof(uint32_t));memcpy(X,in+b,take*sizeof(uint32_t));fft(&plan,X,0);
  for(size_t f=0;f<F;f++){for(size_t j=0;j<L;j++)Y[j]=mc(X[j],H[f*L+j]);fft(&plan,Y,1);size_t end=min(take+width-1,n-b);for(size_t j=0;j<end;j++)out[f*n+b+j]=ac(out[f*n+b+j],Y[j]);}}
 free(H);free(X);free(Y);fft_free(&plan);
}
// Q_l(z)=prod_j(1-r_j^(2^l) z), truncated to cap coefficients.
static void denominator(const Plan *p,const Query *q,size_t count,unsigned l,uint32_t *d,size_t cap){
 memset(d,0,cap*sizeof(uint32_t));d[0]=1;
 for(size_t j=0;j<count;j++){uint32_t e=((uint64_t)q[j].index<<l)&(p->d-1);uint32_t r=power(p->root,e);size_t end=min(j+1,cap-1);for(size_t t=end;t>0;t--)d[t]=sc(d[t],mc(d[t-1],r));}
}
static void series(const Plan *p,const Query *q,size_t count,Vec *out){
 if(count==0)return;
 size_t pn=min(count,p->n),dcap=min(count+1,p->n);uint32_t *d=alloc(dcap,sizeof(uint32_t));denominator(p,q,count,0,d,dcap);
 // Numerator P(z)=(Q_0(z) S(z)) mod z^count. First count sequence
 // values suffice, even when query indices coincide or coefficients vanish.
 Vec *head=alloc(pn,sizeof(Vec));for(size_t j=0;j<count;j++){Vec a=q[j].c;uint32_t r=power(p->root,q[j].index);for(size_t i=0;i<pn;i++){head[i]=plus(head[i],a);if(i+1<pn)a=scale(a,r);}}
 uint32_t *num=alloc(pn*LANES,sizeof(uint32_t));for(unsigned lane=0;lane<LANES;lane++)for(size_t i=0;i<pn;i++)for(size_t j=0;j<=i;j++)num[lane*pn+i]=ac(num[lane*pn+i],mc(head[i-j].a[lane],d[j]));free(head);
 // Q_l(z) Q_l(-z)=Q_(l+1)(z^2). Expand the reciprocal from the
 // smallest prefix, using two short fixed filters at each doubling.
 uint32_t *inv=alloc(1,sizeof(uint32_t));inv[0]=1;size_t n=1;
 for(unsigned l=p->nlog;l>0;l--){size_t cap=min(count+1,2*n),w=(cap+1)/2;denominator(p,q,count,l-1,d,cap);uint32_t *f=alloc(2*w,sizeof(uint32_t));for(size_t i=0;i<cap;i++){uint32_t a=d[i];if(i&1){if(counting)ct.neg++;f[w+i/2]=sub(0,a);}else f[i/2]=a;}
  uint32_t *tmp=alloc(2*n,sizeof(uint32_t));conv_many(inv,n,f,w,2,tmp);free(inv);free(f);inv=alloc(2*n,sizeof(uint32_t));for(size_t i=0;i<n;i++){inv[2*i]=tmp[i];inv[2*i+1]=tmp[n+i];}free(tmp);n*=2;}
 // The five coordinate polynomials share one scalar reciprocal and each
 // block transform of that reciprocal. No extension multiplication needed.
 uint32_t *tmp=alloc(n*LANES,sizeof(uint32_t));conv_many(inv,n,num,pn,LANES,tmp);for(size_t i=0;i<n;i++)for(unsigned j=0;j<LANES;j++)out[i].a[j]=ac(out[i].a[j],tmp[j*n+i]);free(tmp);free(inv);free(num);free(d);
}
static void test_series(void){unsigned cases=0;for(unsigned k=1;k<=8;k++)for(unsigned n=0;n<=k;n++)for(unsigned pat=0;pat<4;pat++)for(unsigned qn=0;qn<4;qn++){size_t count=(size_t[]){0,1,7,32}[qn];Plan p=plan(k,n,root_for(k));Query *q=alloc(count+1,sizeof(Query));Vec *init=alloc(p.n,sizeof(Vec)),*a=alloc(p.n,sizeof(Vec));fixture(&p,q,count,init,pat,12345+cases);memcpy(a,init,p.n*sizeof(Vec));series(&p,q,count,a);oracle(&p,q,count,init,a);free(q);free(init);free(a);destroy(&p);cases++;}printf("{\"series_oracle_cases\":%u}\n",cases);}
static void run_series(unsigned k,unsigned nlog,size_t count,unsigned reps,uint64_t seed,int pattern){
 Plan p=plan(k,nlog,root_for(k));Query *q=alloc(count+1,sizeof(Query));Vec *init=alloc(p.n,sizeof(Vec)),*ref=alloc(p.n,sizeof(Vec)),*out=alloc(p.n,sizeof(Vec));fixture(&p,q,count,init,pattern,seed);memcpy(ref,init,p.n*sizeof(Vec));direct(&p,q,count,ref);Fn f[]={direct,sparse,series};const char *names[]={"direct","sparse","series"};
 for(unsigned r=0;r<reps;r++)for(unsigned jj=0;jj<3;jj++){unsigned j=(jj+r+(unsigned)seed)%3;memcpy(out,init,p.n*sizeof(Vec));double t=now();f[j](&p,q,count,out);double sec=now()-t;assert(memcmp(out,ref,p.n*sizeof(Vec))==0);printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"rep\":%u,\"method\":\"%s\",\"seconds\":%.9f,\"digest\":\"%016"PRIx64"\"}\n",k,nlog,count,seed,r,names[j],sec,digest(out,p.n));}
 for(unsigned j=0;j<3;j++){memcpy(out,init,p.n*sizeof(Vec));ct=(Count){0};counting=1;f[j](&p,q,count,out);counting=0;assert(memcmp(out,ref,p.n*sizeof(Vec))==0);printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"method\":\"%s\",\"add_sub\":%"PRIu64",\"mul\":%"PRIu64",\"neg\":%"PRIu64"}\n",k,nlog,count,seed,names[j],ct.add,ct.mul,ct.neg);}free(q);free(init);free(ref);free(out);destroy(&p);
}
#ifndef SERIES_MAIN
#define SERIES_MAIN main
#endif
int SERIES_MAIN(int argc,char **argv){if(argc==2&&!strcmp(argv[1],"test")){test_series();return 0;}if(argc!=7)return 2;run_series(atoi(argv[1]),atoi(argv[2]),strtoul(argv[3],0,10),atoi(argv[4]),strtoull(argv[5],0,10),atoi(argv[6]));return 0;}
