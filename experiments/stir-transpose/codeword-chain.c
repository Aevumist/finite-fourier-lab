// Post-round-0 WHIR folding chain, with a dense fallback at small sizes.
// The included single-batch experiment and historical drivers remain unchanged.
#include "fold_driver.h"
#define MAX_STAGES 3u

typedef struct {Plan p;unsigned ff;size_t qn;Query *q;Term *fresh;Rows rows;Vec *ood;Vec inc,r[MAX_FOLDS];double row_setup;} Stage;
typedef struct {Stage s[MAX_STAGES];unsigned count;Vec *f,*w,claim;size_t max_terms,n;int compress;} Chain;
static Vec sum_rows(const Term *terms,size_t start,size_t q,const Rows *rows,unsigned ff){
 Vec sum=zero();for(size_t j=start;j<q;j++){const Vec *v=row_view(rows,terms+j,j,ff);uint32_t x=power(GLOBAL_ROOT,terms[j].exp),a=1;Vec val=zero();for(size_t b=0;b<rows->width;b++){val=plus(val,scale(v[b],a));a=mul(a,x);}sum=plus(sum,emul(terms[j].c,val));}return sum;
}
// An actual rank-one Lagrange equality table for each of two OOD points.
// OOD creation/answer work is common; this driver times the weight addition.
static void add_eq(Vec *v,unsigned nlog,Vec coeff){
 Vec *tab=alloc(1ul<<nlog,sizeof(Vec));tab[0]=coeff;size_t n=1;
 for(unsigned j=0;j<nlog;j++){Vec a=random_ef();for(size_t i=0;i<n;i++){Vec hi=emul(tab[i],a);tab[i+n]=hi;tab[i]=minus(tab[i],hi);}n*=2;}
 for(size_t i=0;i<n;i++){v[i]=plus(v[i],tab[i]);}free(tab);
}
static Chain chain_new(int compress,uint64_t seed){
 Chain c={.count=compress?3:2,.compress=compress};unsigned nlog=compress?19:18,rate=compress?5:1,ff=compress?4:6;c.n=1ul<<nlog;
 size_t qs[MAX_STAGES]={compress?45:256,compress?28:60,compress?20:0};for(unsigned i=0;i<c.count;i++)c.max_terms+=qs[i];
 c.f=alloc(c.n,sizeof(Vec));c.w=alloc(c.n,sizeof(Vec));rng=seed;for(size_t i=0;i<c.n;i++){c.f[i]=random_ef();c.w[i]=random_ef();}c.claim=inner(c.f,c.w,c.n);
 Vec *f=alloc(c.n,sizeof(Vec));memcpy(f,c.f,c.n*sizeof(Vec));Term *t=alloc(c.max_terms,sizeof(Term));size_t total=0;
 for(unsigned b=0;b<c.count;b++){
  Stage *s=c.s+b;s->p=plan(nlog+rate,nlog,generator(nlog+rate));s->ff=ff;s->qn=qs[b];s->q=alloc(s->qn,sizeof(Query));s->fresh=alloc(s->qn,sizeof(Term));s->ood=alloc(s->p.n,sizeof(Vec));
  Vec beta=random_ef(),c1=beta,c2=emul(c1,beta),coef=emul(c2,beta);add_eq(s->ood,nlog,c1);add_eq(s->ood,nlog,c2);
  size_t start=total;for(size_t j=0;j<s->qn;j++){s->q[j]=(Query){next()%s->p.d,coef};coef=emul(coef,beta);s->fresh[j]=term_from(s->q[j],s->p.k);t[total++]=s->fresh[j];}
  double setup=now();s->rows=rows_new(f,s->p.n,t,total,ff,nlog-ff+rate+3,!compress);s->row_setup=now()-setup;
  s->inc=plus(inner(f,s->ood,s->p.n),sum_rows(t,start,total,&s->rows,ff));size_t n=s->p.n;
  for(unsigned v=0;v<ff;v++){Vec r=s->r[v]=random_ef();for(size_t i=0;i<n/2;i++)f[i]=fold_pair(f[2*i],f[2*i+1],r);n/=2;
   for(size_t j=0;j<total;j++){uint32_t x=power(GLOBAL_ROOT,t[j].exp);t[j].c=emul(t[j].c,plus(one(),scale(r,sub(x,1))));t[j].exp=(2*t[j].exp)&GLOBAL_MASK;}}
  nlog-=ff;rate+=3;
 }
 free(f);free(t);return c;
}
static void chain_free(Chain *c){for(unsigned b=0;b<c->count;b++){Stage *s=c->s+b;destroy(&s->p);rows_free(&s->rows);free(s->fresh);free(s->q);free(s->ood);}free(c->f);free(c->w);}
static void absorb_pending(Result *z,const Plan *p,Fn method){
 Query *q=alloc(z->q+1,sizeof(Query));unsigned shift=GLOBAL_LOG-p->k;uint32_t mask=(1u<<shift)-1;
 for(size_t j=0;j<z->q;j++){assert(!(z->t[j].exp&mask));q[j]=(Query){z->t[j].exp>>shift,z->t[j].c};}
 method(p,q,z->q,z->w);z->q=0;free(q);
}
typedef struct {Result z;Vec g[MAX_STAGES][MAX_FOLDS][3],claim[MAX_STAGES];double seconds[MAX_STAGES];Count ops[MAX_STAGES];} ChainResult;
// Control already uses a fast absorption method: compressed sparse tree for
// core, joint Newton for the first high-expansion batch, direct at tiny sizes.
static Fn control(const Chain *c,unsigned b){if(!c->compress)return b? sparse:compressed_phase;return b?direct:joint;}
// mode 0: dense control; 1: symbolic throughout; 2: symbolic first batch only.
static ChainResult chain_run(Chain *c,unsigned mode){
 ChainResult res={0};Result *z=&res.z;*z=result_new(c->f,c->w,c->n,NULL,0,c->claim);free(z->t);z->t=alloc(c->max_terms+1,sizeof(Term));
 for(unsigned b=0;b<c->count;b++){
  Stage *s=c->s+b;assert(z->remaining==s->p.n);Count before=ct;double t=now();
  for(size_t i=0;i<z->remaining;i++){z->w[i]=plus(z->w[i],s->ood[i]);}z->claim=plus(z->claim,s->inc);
  int symbolic=mode==1||(mode==2&&b==0);
  if(symbolic){memcpy(z->t+z->q,s->fresh,s->qn*sizeof(Term));z->q+=s->qn;row_fold(z,&s->rows,s->ff,s->r);}
  else if(z->q){memcpy(z->t+z->q,s->fresh,s->qn*sizeof(Term));z->q+=s->qn;absorb_pending(z,&s->p,control(c,b));dense_fold(z,s->ff,s->r);}
  else {dense_absorb(z,&s->p,s->q,s->qn,control(c,b));dense_fold(z,s->ff,s->r);}
  res.seconds[b]=now()-t;res.ops[b]=delta(ct,before);memcpy(res.g[b],z->g,s->ff*3*sizeof(Vec));res.claim[b]=z->claim;
 }
 return res;
}
static void chain_verify(const Chain *c,ChainResult *d,ChainResult *v){
 for(unsigned b=0;b<c->count;b++){assert(!memcmp(d->g[b],v->g[b],c->s[b].ff*3*sizeof(Vec)));assert(eqv(d->claim[b],v->claim[b]));}
 verify_state(&d->z,&v->z,c->s[c->count-1].ff);
}
static uint64_t chain_digest(const Chain *c,const ChainResult *v){
 uint64_t d=digest(v->z.f,v->z.remaining)^digest(v->z.w,v->z.remaining);for(unsigned b=0;b<c->count;b++){d^=digest(&v->claim[b],1);for(unsigned t=0;t<c->s[b].ff;t++)d^=digest(v->g[b][t],3);}return d;
}
static void chain_bench(int compress,unsigned reps,uint64_t seed){
 Chain c=chain_new(compress,seed);ChainResult ref=chain_run(&c,0);const char *names[]={"dense","all_rows","rows_then_dense","dense_aa","all_rows_aa","hybrid_aa"};
 for(unsigned rep=0;rep<=reps;rep++)for(unsigned jj=0;jj<(rep==reps?3:6);jj++){
  unsigned j=rep==reps?jj:(jj+rep+(unsigned)seed)%6;ct=(Count){0};counting=rep==reps;ChainResult v=chain_run(&c,j%3);counting=0;chain_verify(&c,&ref,&v);double sum=0;for(unsigned b=0;b<c.count;b++)sum+=v.seconds[b];
  printf("{\"seed\":%"PRIu64",\"method\":\"%s\",",seed,names[j]);if(rep<reps){printf("\"rep\":%u,\"seconds\":%.9f,\"stages\":[",rep,sum);for(unsigned b=0;b<c.count;b++)printf("%s%.9f",b?",":"",v.seconds[b]);printf("],\"row_setup_seconds_excluded\":[");for(unsigned b=0;b<c.count;b++)printf("%s%.9f",b?",":"",c.s[b].row_setup);printf("],\"digest\":\"%016"PRIx64"\"",chain_digest(&c,&v));}
  else {printf("\"add_sub\":%"PRIu64",\"mul\":%"PRIu64",\"neg\":%"PRIu64",\"stage_ops\":[",ct.add,ct.mul,ct.neg);for(unsigned b=0;b<c.count;b++){Count o=v.ops[b];printf("%s%"PRIu64,b?",":"",o.add+o.mul+o.neg);}printf("]");}printf("}\n");result_free(&v.z);
 }
 result_free(&ref.z);chain_free(&c);
}
int main(int argc,char **argv){if(argc!=4){fprintf(stderr,"usage: codeword-chain compress(0|1) reps seed\n");return 2;}chain_bench(atoi(argv[1]),atoi(argv[2]),strtoull(argv[3],0,10));return 0;}
