// Exact synthetic post-commit WHIR folding experiment. No prover/protocol change.
// Build against the historical, unmodified STIR and persistent drivers.
#include "persistent_driver.h"

#define GLOBAL_LOG 24u
#define GLOBAL_MASK ((1u<<GLOBAL_LOG)-1u)
#define GLOBAL_ROOT UINT32_C(0x6ac49f88)
#define MAX_FOLDS 8u

typedef struct { uint32_t exp; Vec c; } Term; // exp in the fixed 2^24 subgroup
static Vec one(void){return (Vec){{1,0,0,0,0}};}
static Vec zero(void){return (Vec){{0,0,0,0,0}};}
static int eqv(Vec a,Vec b){return memcmp(&a,&b,sizeof(Vec))==0;}
// Power basis X^5=1-X^2. Reduce high coefficients in descending order.
static Vec emul(Vec a,Vec b){
 uint32_t t[9]={0};
 for(unsigned i=0;i<5;i++)for(unsigned j=0;j<5;j++)t[i+j]=ac(t[i+j],mc(a.a[i],b.a[j]));
 for(int i=8;i>=5;i--){t[i-5]=ac(t[i-5],t[i]);t[i-3]=sc(t[i-3],t[i]);}
 return (Vec){{t[0],t[1],t[2],t[3],t[4]}};
}
static Vec fold_pair(Vec a,Vec b,Vec r){return plus(a,emul(r,minus(b,a)));}
static Vec random_ef(void){Vec a;for(unsigned j=0;j<LANES;j++)a.a[j]=next()%P;return a;}
static uint32_t generator(unsigned k){assert(k<=GLOBAL_LOG);return power(GLOBAL_ROOT,1u<<(GLOBAL_LOG-k));}
static int row_index(uint32_t exp,unsigned ff,unsigned log_rows,size_t *out){
 if(ff>GLOBAL_LOG||log_rows>GLOBAL_LOG||exp>GLOBAL_MASK)return 0;
 uint32_t e=(uint32_t)(((uint64_t)exp<<ff)&GLOBAL_MASK),mask=(1u<<(GLOBAL_LOG-log_rows))-1;
 if(e&mask)return 0;
 *out=e>>(GLOBAL_LOG-log_rows);return 1;
}
static Term term_from(Query q,unsigned k){assert(q.index<(1u<<k));return (Term){q.index<<(GLOBAL_LOG-k),q.c};}
// Use the exact same root order as the pinned upstream. A selected row oracle
// evaluates the width-interleaved columns by Horner (not a Fourier transform).
// Its preparation is outside both timed paths: an existing codeword is a premise.
static void horner_row(const Vec *f,size_t n,size_t width,uint32_t x,Vec *out){
 assert(n%width==0);memset(out,0,width*sizeof(Vec));
 for(size_t b=n/width;b>0;b--)for(size_t v=0;v<width;v++)out[v]=plus(scale(out[v],x),f[(b-1)*width+v]);
}
typedef struct {size_t width,height,count;unsigned log_rows;size_t *indices;Vec *values;int full;} Rows;
// Build a full row-major, natural-order RS codeword from the interleaved input.
// Includes zero padding. The base root is the actual pinned upstream generator.
static Vec *full_encode(const Vec *f,size_t n,unsigned ff,unsigned log_rows){
 size_t width=1ul<<ff,height=1ul<<log_rows,nh=n/width;assert(n%width==0&&nh<=height);
 Vec *x=alloc(height*width,sizeof(Vec));
 for(size_t i=0;i<nh;i++)memcpy(x+(size_t)rev((unsigned)i,log_rows)*width,f+i*width,width*sizeof(Vec));
 for(unsigned k=1;k<=log_rows;k++){size_t s=1ul<<k,h=s/2;uint32_t r=generator(k),w=1;
  for(size_t j=0;j<h;j++){for(size_t i=j;i<height;i+=s){Vec *a=x+i*width,*b=x+(i+h)*width;for(size_t v=0;v<width;v++){Vec u=a[v],t=scale(b[v],w);a[v]=plus(u,t);b[v]=minus(u,t);}}w=mul(w,r);}
 }
 return x;
}
static Rows rows_new(const Vec *f,size_t n,const Term *t,size_t q,unsigned ff,unsigned log_rows,int full){
 assert(ff<=MAX_FOLDS&&ff<=logceil(n)&&log_rows<=GLOBAL_LOG);
 Rows r={.width=1ul<<ff,.height=1ul<<log_rows,.count=q,.log_rows=log_rows,.full=full};r.indices=alloc(q+1,sizeof(size_t));
 r.values=full?full_encode(f,n,ff,log_rows):alloc((q+1)*r.width,sizeof(Vec));
 Vec *oracle_row=full?alloc(r.width,sizeof(Vec)):NULL;
 for(size_t j=0;j<q;j++){
  assert(row_index(t[j].exp,ff,log_rows,r.indices+j));
  uint32_t x=power(generator(log_rows),(uint32_t)r.indices[j]);
  if(full){horner_row(f,n,r.width,x,oracle_row);assert(!memcmp(oracle_row,r.values+r.indices[j]*r.width,r.width*sizeof(Vec)));}
  else horner_row(f,n,r.width,x,r.values+j*r.width);
 }
 free(oracle_row);return r;
}
static void rows_free(Rows *r){free(r->indices);free(r->values);}
static const Vec *row_view(const Rows *r,const Term *t,size_t j,unsigned ff){
 size_t i=SIZE_MAX;assert(j<r->count&&row_index(t->exp,ff,r->log_rows,&i)&&i==r->indices[j]);
 return r->values+(r->full?i:j)*r->width;
}

typedef struct {Vec g[MAX_FOLDS][3],claim;size_t remaining;Vec *f,*w;Term *t;size_t q;Count absorb,fold;} Result;
static Count delta(Count b,Count a){return (Count){b.add-a.add,b.mul-a.mul,b.neg-a.neg,b.copy-a.copy};}
static Result result_new(const Vec *f,const Vec *w,size_t n,const Term *t,size_t q,Vec claim){
 Result z={.claim=claim,.remaining=n,.q=q};z.f=alloc(n,sizeof(Vec));z.w=alloc(n,sizeof(Vec));z.t=alloc(q+1,sizeof(Term));memcpy(z.f,f,n*sizeof(Vec));memcpy(z.w,w,n*sizeof(Vec));if(q)memcpy(z.t,t,q*sizeof(Term));return z;
}
static void result_free(Result *z){free(z->f);free(z->w);free(z->t);}
static Vec inner(const Vec *f,const Vec *w,size_t n){Vec a=zero();for(size_t i=0;i<n;i++)a=plus(a,emul(f[i],w[i]));return a;}
// The dense reference already uses the strongest prior independent arithmetic
// candidates for the absorption, not the original Q*N extension table path.
static void dense_absorb(Result *z,const Plan *p,const Query *q,size_t count,Fn method){
 Count b=ct;method(p,q,count,z->w);z->absorb=delta(ct,b);z->q=0;
}
static void dense_messages(const Result *z,Vec *c0,Vec *c2){
 *c0=zero();*c2=zero();for(size_t i=0;i<z->remaining/2;i++){
  Vec flo=z->f[2*i],fhi=z->f[2*i+1],wlo=z->w[2*i],whi=z->w[2*i+1];
  *c0=plus(*c0,emul(flo,wlo));*c2=plus(*c2,emul(minus(fhi,flo),minus(whi,wlo)));
 }
}
static void record_fold(Result *z,unsigned t,Vec c0,Vec c2,Vec r){
 Vec c1=minus(minus(z->claim,plus(c0,c0)),c2);z->g[t][0]=c0;z->g[t][1]=c1;z->g[t][2]=c2;
 // r is the already sampled challenge in this experiment. Real protocol must
 // observe all 3 messages and grind BEFORE sampling it, as upstream does.
 z->claim=plus(c0,emul(r,plus(c1,emul(r,c2))));
 size_t h=z->remaining/2;for(size_t i=0;i<h;i++){z->f[i]=fold_pair(z->f[2*i],z->f[2*i+1],r);z->w[i]=fold_pair(z->w[2*i],z->w[2*i+1],r);}z->remaining=h;
}
static void dense_fold(Result *z,unsigned ff,const Vec *r){Count b=ct;for(unsigned s=0;s<ff;s++){Vec c0,c2;dense_messages(z,&c0,&c2);record_fold(z,s,c0,c2,r[s]);}z->fold=delta(ct,b);}
// State: monomial terms are NOT included in z->w. Existing committed rows
// are gathered once, and their lanes are folded with the same challenges.
// root_t^(width_t) remains invariant under root squaring / width halving.
static void row_fold(Result *z,const Rows *rows,unsigned ff,const Vec *r){
 Count before=ct;size_t width=rows->width,original=width;assert(width==(1ul<<ff)&&rows->count==z->q);
 Vec *lanes=alloc((z->q+1)*width,sizeof(Vec));
 for(size_t j=0;j<z->q;j++)memcpy(lanes+j*width,row_view(rows,z->t+j,j,ff),width*sizeof(Vec));
 for(unsigned s=0;s<ff;s++){
  Vec c0,c2;dense_messages(z,&c0,&c2);
  for(size_t j=0;j<z->q;j++){
   Vec *v=lanes+j*original;uint32_t x=power(GLOBAL_ROOT,z->t[j].exp),xx=mc(x,x),a=1;
   Vec even=zero(),diff=zero();
   for(size_t i=0;i<width/2;i++){
    even=plus(even,scale(v[2*i],a));diff=plus(diff,scale(minus(v[2*i+1],v[2*i]),a));if(i+1<width/2)a=mc(a,xx);
   }
   c0=plus(c0,emul(z->t[j].c,even));c2=plus(c2,emul(z->t[j].c,scale(diff,sc(x,1))));
  }
  record_fold(z,s,c0,c2,r[s]);
  for(size_t j=0;j<z->q;j++){
   Vec *v=lanes+j*original;uint32_t x=power(GLOBAL_ROOT,z->t[j].exp);
   z->t[j].c=emul(z->t[j].c,plus(one(),scale(r[s],sc(x,1))));z->t[j].exp=(2u*z->t[j].exp)&GLOBAL_MASK;
   if(s+1<ff)for(size_t i=0;i<width/2;i++)v[i]=fold_pair(v[2*i],v[2*i+1],r[s]);
  }
  width/=2;
 }
 free(lanes);z->fold=delta(ct,before);
}
// Independent slow materialization of *remaining* terms, only to check the
// entire final state. This is not part of the candidate's measured work.
static void materialize(Result *z){
 for(size_t j=0;j<z->q;j++){uint32_t x=power(GLOBAL_ROOT,z->t[j].exp);Vec a=z->t[j].c;for(size_t i=0;i<z->remaining;i++){z->w[i]=plus(z->w[i],a);a=scale(a,x);}}z->q=0;
}
static void verify_state(Result *d,Result *c,unsigned ff){
 assert(d->remaining==c->remaining&&eqv(d->claim,c->claim));assert(!memcmp(d->g,c->g,ff*3*sizeof(Vec)));assert(!memcmp(d->f,c->f,d->remaining*sizeof(Vec)));materialize(c);assert(!memcmp(d->w,c->w,d->remaining*sizeof(Vec)));assert(eqv(d->claim,inner(d->f,d->w,d->remaining)));assert(eqv(c->claim,inner(c->f,c->w,c->remaining)));
}
// Initial claim derives from the actual f and dense weight plus independent
// monomial dot products using the original root evaluations, outside timing.
static Vec initial_claim(const Vec *f,const Vec *w,size_t n,const Term *t,size_t count,const Rows *rows,unsigned ff){
 Vec claim=inner(f,w,n);for(size_t j=0;j<count;j++){const Vec *v=row_view(rows,t+j,j,ff);uint32_t x=power(GLOBAL_ROOT,t[j].exp),a=1;Vec val=zero();for(size_t b=0;b<rows->width;b++){val=plus(val,scale(v[b],a));a=mul(a,x);}claim=plus(claim,emul(t[j].c,val));}return claim;
}
static void make_inputs(Plan *p,Query *q,Term *terms,size_t count,Vec *f,Vec *w,Vec *r,unsigned ff,int pat,uint64_t seed){
 fixture(p,q,count,w,pat,seed);Vec beta=random_ef(),c=random_ef(); // actual geometric batching powers in half of cases
 for(size_t j=0;j<count;j++){if((pat&1)||pat==4){q[j].c=c;c=emul(c,beta);}terms[j]=term_from(q[j],p->k);}
 for(size_t i=0;i<p->n;i++){f[i]=random_ef();}
 for(unsigned s=0;s<ff;s++){r[s]=random_ef();if(pat==2&&s==0)r[s]=zero();if(pat==3&&s==0)r[s]=one();}
}
static void one_case(unsigned k,unsigned nlog,size_t qn,unsigned ff,unsigned rate,int pat,uint64_t seed,int full){
 Plan p=plan(k,nlog,generator(k));Query *q=alloc(qn+1,sizeof(Query));Term *t=alloc(qn+1,sizeof(Term));Vec *f=alloc(p.n,sizeof(Vec)),*w=alloc(p.n,sizeof(Vec)),r[MAX_FOLDS];make_inputs(&p,q,t,qn,f,w,r,ff,pat,seed);
 unsigned lr=nlog-ff+rate;Rows rows=rows_new(f,p.n,t,qn,ff,lr,full);Vec claim=initial_claim(f,w,p.n,t,qn,&rows,ff);
 Result d=result_new(f,w,p.n,t,qn,claim),c=result_new(f,w,p.n,t,qn,claim);dense_absorb(&d,&p,q,qn,direct);assert(eqv(inner(d.f,d.w,p.n),claim));dense_fold(&d,ff,r);row_fold(&c,&rows,ff,r);verify_state(&d,&c,ff);result_free(&d);result_free(&c);rows_free(&rows);destroy(&p);free(q);free(t);free(f);free(w);
}
// Two consecutive batches: old terms are analytically carried, then new
// queries appended at a new nested subgroup. No materialization between them.
static void two_batches(unsigned nlog,unsigned ff1,unsigned ff2,size_t q1,size_t q2,uint64_t seed){
 unsigned k=nlog+1,rate=4;Plan p=plan(k,nlog,generator(k));Query *q=alloc(q1+q2+1,sizeof(Query));Term *t=alloc(q1+q2+1,sizeof(Term));Vec *f=alloc(p.n,sizeof(Vec)),*w=alloc(p.n,sizeof(Vec)),r[MAX_FOLDS];make_inputs(&p,q,t,q1,f,w,r,ff1,0,seed);Rows rows=rows_new(f,p.n,t,q1,ff1,nlog-ff1+rate,1);Vec claim=initial_claim(f,w,p.n,t,q1,&rows,ff1);
 Result d=result_new(f,w,p.n,t,q1,claim),c=result_new(f,w,p.n,t,q1,claim);dense_absorb(&d,&p,q,q1,direct);dense_fold(&d,ff1,r);row_fold(&c,&rows,ff1,r);assert(eqv(d.claim,c.claim)&&!memcmp(d.g,c.g,ff1*3*sizeof(Vec)));rows_free(&rows);destroy(&p);
 // Add new OOD/dense values to both representations; add fresh monomial
 // terms on the previous commitment domain, keeping the existing ones.
 unsigned n2=nlog-ff1,k2=n2+rate;Plan p2=plan(k2,n2,generator(k2));size_t n=p2.n;assert(n==d.remaining&&n==c.remaining);
 for(size_t i=0;i<n;i++){Vec v=random_ef();d.w[i]=plus(d.w[i],v);c.w[i]=plus(c.w[i],v);Vec inc=emul(d.f[i],v);d.claim=plus(d.claim,inc);c.claim=plus(c.claim,inc);}
 c.t=realloc(c.t,(q1+q2+1)*sizeof(Term));assert(c.t);for(size_t j=0;j<q2;j++){q[j]=(Query){next()%p2.d,random_ef()};c.t[q1+j]=term_from(q[j],k2);}c.q=q1+q2;
 Rows r2=rows_new(c.f,n,c.t,c.q,ff2,n2-ff2+rate+3,1);
 for(size_t j=q1;j<c.q;j++){
  const Vec *row=row_view(&r2,c.t+j,j,ff2);uint32_t x=power(GLOBAL_ROOT,c.t[j].exp),a=1;Vec val=zero();
  for(size_t b=0;b<r2.width;b++){val=plus(val,scale(row[b],a));a=mul(a,x);}
  c.claim=plus(c.claim,emul(c.t[j].c,val));d.claim=plus(d.claim,emul(c.t[j].c,val));
 }
 assert(eqv(c.claim,initial_claim(c.f,c.w,n,c.t,c.q,&r2,ff2)));direct(&p2,q,q2,d.w);assert(eqv(d.claim,inner(d.f,d.w,n))&&eqv(d.claim,c.claim));for(unsigned s=0;s<ff2;s++)r[s]=random_ef();dense_fold(&d,ff2,r);row_fold(&c,&r2,ff2,r);verify_state(&d,&c,ff2);result_free(&d);result_free(&c);rows_free(&r2);destroy(&p2);free(q);free(t);free(f);free(w);
}
static void tests_rows(void){
 assert(power(GLOBAL_ROOT,1u<<24)==1&&power(GLOBAL_ROOT,1u<<23)==P-1);size_t ix;assert(!row_index(1,1,5,&ix));assert(row_index(0,1,0,&ix)&&ix==0);assert(!row_index(1,25,5,&ix));
 // Check extension reduction with an independent elementary basis identity.
 Vec x={{0,1,0,0,0}},v=one();for(int i=0;i<5;i++)v=emul(v,x);assert(eqv(v,(Vec){{1,0,P-1,0,0}}));
 unsigned cases=0;for(unsigned n=1;n<=8;n++)for(unsigned ff=1;ff<=min(n,4);ff++)for(unsigned pat=0;pat<4;pat++)for(unsigned q=0;q<5;q++){
  size_t count=(size_t[]){0,1,7,16,33}[q];one_case(n+1,n,count,ff,1,pat,9000+cases,(cases&1)==0);cases++;
 }
 unsigned chains=0;for(unsigned n=4;n<=8;n++)for(unsigned a=1;a<=2;a++)for(unsigned b=1;b<=2;b++)for(unsigned q=0;q<3;q++){two_batches(n,a,b,(size_t[]){0,7,13}[q],(size_t[]){9,0,11}[q],23400+chains);chains++;}
 printf("{\"single_batches\":%u,\"two_batch_chains\":%u,\"root_guard\":true,\"field_identity\":true}\n",cases,chains);
}
static void run_rows(unsigned k,unsigned nlog,size_t count,unsigned ff,unsigned rate,unsigned reps,uint64_t seed,int full){
 Plan p=plan(k,nlog,generator(k));Query *q=alloc(count+1,sizeof(Query));Term *t=alloc(count+1,sizeof(Term));Vec *f=alloc(p.n,sizeof(Vec)),*w=alloc(p.n,sizeof(Vec)),r[MAX_FOLDS];make_inputs(&p,q,t,count,f,w,r,ff,4,seed);
 double setup=now();Rows rows=rows_new(f,p.n,t,count,ff,nlog-ff+rate,full);setup=now()-setup;Vec claim=initial_claim(f,w,p.n,t,count,&rows,ff);
 const char *names[]={"sparse_dense","phase_dense","joint_dense","row_fold","sparse_aa","row_aa"};Fn absorb[]={sparse,compressed_phase,joint,NULL,sparse,NULL};
 Result ref=result_new(f,w,p.n,t,count,claim);dense_absorb(&ref,&p,q,count,sparse);assert(eqv(inner(ref.f,ref.w,p.n),claim));dense_fold(&ref,ff,r);
 for(unsigned rep=0;rep<=reps;rep++)for(unsigned jj=0;jj<(rep==reps?4:6);jj++){
  unsigned j=rep==reps?jj:(jj+rep+(unsigned)seed)%6;Result z=result_new(f,w,p.n,t,count,claim);ct=(Count){0};counting=rep==reps;double start=now(),abs_sec=0;
  if(absorb[j]){dense_absorb(&z,&p,q,count,absorb[j]);abs_sec=now()-start;dense_fold(&z,ff,r);}else row_fold(&z,&rows,ff,r);
  double elapsed=now()-start;counting=0;Count all=ct;verify_state(&ref,&z,ff);
  if(rep==reps)printf("{\"seed\":%"PRIu64",\"method\":\"%s\",\"add_sub\":%"PRIu64",\"mul\":%"PRIu64",\"neg\":%"PRIu64",\"absorb_ops\":%"PRIu64",\"fold_ops\":%"PRIu64"}\n",seed,names[j],all.add,all.mul,all.neg,z.absorb.add+z.absorb.mul+z.absorb.neg,z.fold.add+z.fold.mul+z.fold.neg);
  else {uint64_t dg=digest(z.f,z.remaining)^digest(z.w,z.remaining)^digest(&z.claim,1);for(unsigned s=0;s<ff;s++){dg^=digest(z.g[s],3);}
   printf("{\"seed\":%"PRIu64",\"rep\":%u,\"method\":\"%s\",\"seconds\":%.9f,\"absorb_seconds\":%.9f,\"row_setup_seconds_excluded\":%.9f,\"full_codeword\":%s,\"remaining\":%zu,\"digest\":\"%016"PRIx64"\"}\n",seed,rep,names[j],elapsed,abs_sec,setup,full?"true":"false",z.remaining,dg);}
  result_free(&z);
 }
 result_free(&ref);rows_free(&rows);destroy(&p);free(q);free(t);free(f);free(w);
}
int main(int argc,char **argv){if(argc==2&&!strcmp(argv[1],"test")){tests_rows();return 0;}if(argc!=9){fprintf(stderr,"usage: codeword-fold k nlog queries ff rate reps seed full | test\n");return 2;}run_rows(atoi(argv[1]),atoi(argv[2]),strtoul(argv[3],0,10),atoi(argv[4]),atoi(argv[5]),atoi(argv[6]),strtoull(argv[7],0,10),atoi(argv[8]));return 0;}
