// Proof-local persistent reciprocal spectra and direct vector-series lifting.
// Build with a generated header that only renames the historical driver main.
#include "newton_driver.h"

typedef struct {
 FFT fft;
 size_t width,block,slots;
 uint32_t *spectra,*x,*y,*h;
 size_t *valid;
 uint64_t built,reused;
 int cache,prune;
} Spectra;
static Spectra spectra_new(size_t width,size_t maxn,int cache,int prune){
 unsigned k=logceil(4*width);FFT f=fft_plan(k);
 size_t block=f.n-width+1,slots=(maxn+block-1)/block;
 Spectra s={.fft=f,.width=width,.block=block,.slots=slots,.cache=cache,.prune=prune};
 s.spectra=alloc((cache?slots:1)*f.n,sizeof(uint32_t));s.valid=alloc(slots,sizeof(size_t));s.x=alloc(f.n,sizeof(uint32_t));s.y=alloc(f.n,sizeof(uint32_t));s.h=alloc((LANES+1)*f.n,sizeof(uint32_t));return s;
}
static void spectra_free(Spectra *s){free(s->spectra);free(s->valid);free(s->x);free(s->y);free(s->h);fft_free(&s->fft);}
static void transform_filter(Spectra *s,const uint32_t *coeff,size_t len,uint32_t *out){size_t L=s->fft.n;memset(out,0,L*sizeof(uint32_t));memcpy(out,coeff,len*sizeof(uint32_t));fft_dif(&s->fft,out);for(size_t i=0;i<L;i++)out[i]=mc(out[i],s->fft.inv);}
// D*x above the end of a length-n prefix depends only on its last width
// entries. A length >= 2*width+1 cyclic product cannot wrap into that tail.
static void tail_filter(Spectra *s,const uint32_t *seq,size_t n,const uint32_t *dhat,uint32_t *err){
 size_t L=s->fft.n,w=s->width;assert(n>=w);
 memset(s->x,0,L*sizeof(uint32_t));memcpy(s->x,seq+n-w,w*sizeof(uint32_t));fft_dif(&s->fft,s->x);
 for(size_t i=0;i<L;i++){s->y[i]=mc(s->x[i],dhat[i]);}fft_dit_back(&s->fft,s->y);
 for(size_t i=0;i<w;i++){err[i]=sub(0,s->y[w+i]);if(counting)ct.neg++;}
}
// Inverse output interval: a requested index projects to its residue
// modulo each earlier radix-2 stage. Only the butterflies whose outputs
// are in that projection are needed; no discarded values become inputs.
static void inverse_range(const FFT *f,uint32_t *x,size_t lo,size_t take){
 assert(take&&lo+take<=f->n);
 for(size_t s=2;s<=f->n;s*=2){size_t h=s/2,stride=f->n/s;
  if(take>=s){for(size_t i=0;i<f->n;i+=s)for(size_t j=0;j<h;j++){uint32_t a=x[i+j],b=mc(x[i+h+j],f->bw[j*stride]);x[i+j]=ac(a,b);x[i+h+j]=sc(a,b);}}
  else if(s==f->n){size_t end=lo+take;
   // Non-wrapping interval at the final stage. The two output halves
   // overlap in their input pairs, so compute each required twiddle once.
   size_t al=min(lo,h),ar=min(end,h),bl=lo>h?lo-h:0,br=end>h?end-h:0;
   size_t first=al<bl?al:bl,last=ar>br?ar:br;
   for(size_t j=first;j<last;j++){int aok=j>=al&&j<ar,bok=j>=bl&&j<br;if(aok||bok){uint32_t a=x[j],b=mc(x[h+j],f->bw[j]);if(aok)x[j]=ac(a,b);if(bok)x[h+j]=sc(a,b);}}
  }else{
   size_t start=lo&(s-1);
   for(size_t i=0;i<f->n;i+=s)for(size_t j=0;j<h;j++){int aok=((j-start)&(s-1))<take,bok=((j+h-start)&(s-1))<take;if(aok||bok){uint32_t a=x[i+j],b=mc(x[i+h+j],f->bw[j*stride]);if(aok)x[i+j]=ac(a,b);if(bok)x[i+h+j]=sc(a,b);}}
  }
 }
}
// R_n is an immutable prefix, even while future coefficients are appended.
// Reuse only windows whose full contents are unchanged. A formerly partial
// last window is rebuilt when its valid length grows. A cache-free control
// executes the identical overlap-save arithmetic but rebuilds each window.
static void apply_filters(Spectra *s,const uint32_t *r,size_t n,const uint32_t *f,size_t F,uint32_t **out){
 size_t L=s->fft.n,w=s->width,B=s->block;assert(F<=LANES+1&&n>=w);
 for(size_t j=0;j<F;j++)transform_filter(s,f+j*w,w,s->h+j*L);
 for(size_t b=0;b<n;b+=B){size_t slot=b/B,take=min(B,n-b),prefix=min(b,w-1);assert(slot<s->slots);
  uint32_t *X=s->spectra+(s->cache?slot*L:0);
  if(!s->cache||s->valid[slot]!=take){memset(X,0,L*sizeof(uint32_t));memcpy(X+w-1-prefix,r+b-prefix,(prefix+take)*sizeof(uint32_t));fft_dif(&s->fft,X);s->valid[slot]=take;s->built++;}else{s->reused++;}
  for(size_t j=0;j<F;j++){for(size_t i=0;i<L;i++)s->y[i]=mc(X[i],s->h[j*L+i]);if(s->prune)inverse_range(&s->fft,s->y,w-1,take);else fft_dit_back(&s->fft,s->y);memcpy(out[j]+b,s->y+w-1,take*sizeof(uint32_t));}
 }
}
static uint64_t last_built,last_reused;
static void joint_generic(const Plan *p,const Query *q,size_t count,Vec *out,int cache,int prune){
 last_built=last_reused=0;
 if(!count)return;
 size_t n=p->n,w=count,B=1ul<<logceil(w);
 if(B>=n||w<4){sparse(p,q,count,out);return;}
 // The head of S is obtained directly as a sparse prefix transform. We do
 // not construct P or evaluate Q^2 power sums. D(z)S(z) has degree < w.
 uint32_t *d=alloc(w+1,sizeof(uint32_t));denominator(p,q,count,0,d,w+1);
 uint32_t *initial=short_inverse(d,w+1,B,conv_many),*r=alloc(n/2,sizeof(uint32_t));memcpy(r,initial,B*sizeof(uint32_t));free(initial);
 uint32_t *seq=alloc(n*LANES,sizeof(uint32_t));Vec *head=alloc(B,sizeof(Vec));Query *a=alloc(count,sizeof(Query));size_t m=prepare(a,q,count,p);sparse_node(p,a,m,p->k,B,head,p->scratch);
 for(size_t i=0;i<B;i++){for(size_t j=0;j<LANES;j++)seq[j*n+i]=head[i].a[j];}free(a);free(head);
 Spectra s=spectra_new(w,n/2,cache,prune);uint32_t *dhat=alloc(s.fft.n,sizeof(uint32_t));transform_filter(&s,d,w+1,dhat);free(d);
 uint32_t *err=alloc((LANES+1)*w,sizeof(uint32_t));
 for(size_t t=B;t<n;t*=2){
  size_t F=LANES+(2*t<n);uint32_t *dst[LANES+1];
  for(size_t j=0;j<LANES;j++){tail_filter(&s,seq+j*n,t,dhat,err+j*w);dst[j]=seq+j*n+t;}
  if(F>LANES){tail_filter(&s,r,t,dhat,err+LANES*w);dst[LANES]=r+t;}
  apply_filters(&s,r,t,err,F,dst);
 }
 last_built=s.built;last_reused=s.reused;
 for(size_t i=0;i<n;i++)for(size_t j=0;j<LANES;j++)out[i].a[j]=ac(out[i].a[j],seq[j*n+i]);
 free(err);free(dhat);spectra_free(&s);free(r);free(seq);
}
static void joint(const Plan *p,const Query *q,size_t c,Vec *o){joint_generic(p,q,c,o,1,0);}
static void joint_pruned(const Plan *p,const Query *q,size_t c,Vec *o){joint_generic(p,q,c,o,1,1);}
static void joint_uncached(const Plan *p,const Query *q,size_t c,Vec *o){joint_generic(p,q,c,o,0,0);}
// Compress maximal unary frequency-tree paths into one modulation. A common
// low-bit residue u gives f(i)=root_k^(u*i)*g(i mod 2^m). The root phase is
// scalar, so it need not be applied to all five planes at every skipped level.
static void phase_node(const Plan *p,const Query *q,size_t count,unsigned k,size_t l,Vec *out,Vec *scratch){
 assert(count&&l&&l<=(1ul<<k));if(!k){assert(count==1&&l==1);*out=q[0].c;return;}
 uint32_t mask=(1u<<k)-1,delta=(q[0].index^q[count-1].index)&mask;
 unsigned m=0;for(uint32_t v=delta;v;v>>=1)m++;
 if(m<k){
  size_t period=1ul<<m,c=min(l,period);unsigned u=rev((q[0].index&mask)>>m,k-m);
  phase_node(p,q,count,m,c,scratch,scratch+c);
  if(!u){for(size_t i=0;i<l;i++)out[i]=scratch[i&(period-1)];return;}
  unsigned tz=0;for(unsigned v=u;!(v&1);v>>=1)tz++;
  unsigned kk=k-tz;size_t half=1ul<<(kk-1),span=min(l,half);uint32_t phase=1,step=power(p->root,u<<(p->k-k));
  size_t twlen=min(p->n,half);unsigned odd=u>>tz;
  for(size_t i=0;i<span;i++){
   uint32_t v;if(twlen==half){size_t j=(i*odd)&((half<<1)-1);v=p->tw[kk][j&(half-1)];if(j&half){v=sub(0,v);if(counting)ct.neg++;}}
   else{v=phase;if(i+1<span)phase=mc(phase,step);}
   out[i]=scale(scratch[i&(period-1)],v);
  }
  for(size_t i=span;i<l;i++){size_t j=i&((half<<1)-1);out[i]=(j&half)?neg(out[j&(half-1)]):out[j];}
  return;
 }
 size_t h=1ul<<(k-1),c=min(l,h),mid=0;while(mid<count&&!(q[mid].index&h))mid++;assert(mid&&mid<count);
 phase_node(p,q,mid,k-1,c,out,scratch+c);phase_node(p,q+mid,count-mid,k-1,c,scratch,scratch+c);
 for(size_t i=0;i<c;i++){Vec u=out[i],t=scale(scratch[i],p->tw[k][i]);out[i]=plus(u,t);if(i+h<l)out[i+h]=minus(u,t);}
}
static void compressed_phase(const Plan *p,const Query *q,size_t count,Vec *out){if(!count)return;Query *a=alloc(count,sizeof(Query));Vec *x=alloc(p->n,sizeof(Vec));size_t m=prepare(a,q,count,p);phase_node(p,a,m,p->k,p->n,x,p->scratch);for(size_t i=0;i<p->n;i++)out[i]=plus(out[i],x[i]);free(x);free(a);}
static void test_persistent(void){unsigned cases=0;for(unsigned k=1;k<=9;k++)for(unsigned n=0;n<=k;n++)for(unsigned pat=0;pat<4;pat++)for(unsigned qn=0;qn<6;qn++){
 size_t count=(size_t[]){0,1,4,7,16,33}[qn];Plan p=plan(k,n,root_for(k));Query *q=alloc(count+1,sizeof(Query));Vec *init=alloc(p.n,sizeof(Vec)),*a=alloc(p.n,sizeof(Vec));fixture(&p,q,count,init,pat,39240+cases);
 memcpy(a,init,p.n*sizeof(Vec));joint(&p,q,count,a);oracle(&p,q,count,init,a);memcpy(a,init,p.n*sizeof(Vec));joint_uncached(&p,q,count,a);oracle(&p,q,count,init,a);memcpy(a,init,p.n*sizeof(Vec));compressed_phase(&p,q,count,a);oracle(&p,q,count,init,a);memcpy(a,init,p.n*sizeof(Vec));joint_pruned(&p,q,count,a);oracle(&p,q,count,init,a);free(q);free(init);free(a);destroy(&p);cases++;
 }printf("{\"persistent_oracle_cases\":%u}\n",cases);}
static void run_persistent(unsigned k,unsigned nlog,size_t count,unsigned reps,uint64_t seed,int pattern){
 Plan p=plan(k,nlog,root_for(k));Query *q=alloc(count+1,sizeof(Query));Vec *init=alloc(p.n,sizeof(Vec)),*ref=alloc(p.n,sizeof(Vec)),*out=alloc(p.n,sizeof(Vec));fixture(&p,q,count,init,pattern,seed);memcpy(ref,init,p.n*sizeof(Vec));direct(&p,q,count,ref);
 Fn f[]={sparse,short_newton,saved_newton,joint_uncached,joint,compressed_phase,joint_pruned,sparse,joint,joint_pruned};const char *names[]={"sparse","short_newton","saved_newton","joint_uncached","joint","compressed_phase","joint_pruned","sparse_aa","joint_aa","pruned_aa"};
 for(unsigned r=0;r<reps;r++)for(unsigned jj=0;jj<10;jj++){unsigned j=(jj+r+(unsigned)seed)%10;memcpy(out,init,p.n*sizeof(Vec));last_built=last_reused=0;double t=now();f[j](&p,q,count,out);double sec=now()-t;assert(memcmp(out,ref,p.n*sizeof(Vec))==0);printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"rep\":%u,\"method\":\"%s\",\"seconds\":%.9f,\"digest\":\"%016"PRIx64"\"}\n",k,nlog,count,seed,r,names[j],sec,digest(out,p.n));}
 for(unsigned j=0;j<7;j++){memcpy(out,init,p.n*sizeof(Vec));last_built=last_reused=0;ct=(Count){0};counting=1;f[j](&p,q,count,out);counting=0;assert(memcmp(out,ref,p.n*sizeof(Vec))==0);printf("{\"k\":%u,\"nlog\":%u,\"queries\":%zu,\"seed\":%"PRIu64",\"method\":\"%s\",\"add_sub\":%"PRIu64",\"mul\":%"PRIu64",\"neg\":%"PRIu64",\"built\":%"PRIu64",\"reused\":%"PRIu64"}\n",k,nlog,count,seed,names[j],ct.add,ct.mul,ct.neg,last_built,last_reused);}
 free(q);free(init);free(ref);free(out);destroy(&p);
}
int main(int argc,char **argv){if(argc==2&&!strcmp(argv[1],"test")){test_persistent();return 0;}if(argc!=7)return 2;run_persistent(atoi(argv[1]),atoi(argv[2]),strtoul(argv[3],0,10),atoi(argv[4]),strtoull(argv[5],0,10),atoi(argv[6]));return 0;}
