// Same canonical-field arithmetic and coset control as the projection driver.
#define main projection_main
#include "project.c"
#undef main

#define B 4
#define C 16
static void ext_mul(F out[E],const F a[E],const F b[E]){
    F t[9]={0};for(unsigned i=0;i<E;i++)for(unsigned j=0;j<E;j++)t[i+j]=add(t[i+j],mul(a[i],b[j]));
    for(int i=8;i>=5;i--){t[i-5]=add(t[i-5],t[i]);t[i-3]=sub(t[i-3],t[i]);}
    memcpy(out,t,E*sizeof(F));
}
static void coefficient_weights(F *w,unsigned K){
    F a[2][2][E]={0},lam[E],p[E]={1};
    for(unsigned i=0;i<2;i++)for(unsigned j=0;j<E;j++){
        a[i][1][j]=rnd();a[i][0][j]=sub(j==0,a[i][1][j]);
    }
    for(unsigned j=0;j<E;j++)lam[j]=rnd();
    for(unsigned s=0;s<K;s++){
        for(unsigned v=0;v<B;v++){
            F t[E];ext_mul(t,a[0][v&1],a[1][v>>1]);ext_mul(w+(s*B+v)*E,t,p);
        }
        ext_mul(p,p,lam);
    }
}
// Fixed-seed K=1 has invertible first-four coordinate minor. Eliminate to
// derive the omitted coordinate from the ORIGINAL four public-basis coordinates.
static void make_basis(F basis[E][E],const F *w){
    F a[B][E];memcpy(a,w,sizeof(a));
    for(unsigned j=0;j<B;j++){
        unsigned k=j;while(k<B&&!a[k][j])k++;assert(k<B);
        for(unsigned h=0;h<E;h++){F x=a[j][h];a[j][h]=a[k][h];a[k][h]=x;}
        F inv=power(a[j][j],P-2);for(unsigned h=0;h<E;h++)a[j][h]=mul(a[j][h],inv);
        for(unsigned k2=0;k2<B;k2++)if(k2!=j){F z=a[k2][j];for(unsigned h=0;h<E;h++)a[k2][h]=sub(a[k2][h],mul(z,a[j][h]));}
        basis[j][E-1]=a[j][E-1]; // overwritten below after full elimination
    }
    for(unsigned i=0;i<B;i++)basis[i][E-1]=a[i][E-1];
}
static void dot(F *out,const F *in,const F *weights,unsigned K,unsigned rank){
    for(unsigned j=0;j<rank;j++){
        F x=mul(in[0],weights[j]);
        for(unsigned l=1;l<K*B;l++)x=add(x,mul(in[l],weights[l*E+j]));
        out[j]=x;
    }
}
static void recover(F *out,const F *old,const F *weights,const F basis[E][E],
                    const F *scale,const F *itw,size_t d,unsigned K,unsigned rank){
    unsigned width=K*B;
    for(size_t i=0;i<d;i++){
        F row[C*E];
        for(unsigned l=0;l<C;l++)dot(row+reverse(l,4)*rank,old+(i+d*l)*width,weights,K,rank);
        fft(row,C,rank,itw);
        for(unsigned v=0;v<C;v++){
            F *dst=out+(i*C+v)*E;const F *src=row+v*rank;
            for(unsigned j=0;j<rank;j++)dst[j]=mul(src[j],scale[i*C+v]);
            if(rank==B){F z=mul(dst[0],basis[0][E-1]);for(unsigned j=1;j<B;j++)z=add(z,mul(dst[j],basis[j][E-1]));dst[E-1]=z;}
        }
    }
}
int main(int argc,char **argv){
    if(argc!=5){fprintf(stderr,"usage: overlap log_degree stripes repeats seed\n");return 2;}
    unsigned k=(unsigned)strtoul(argv[1],0,10),K=(unsigned)strtoul(argv[2],0,10),reps=(unsigned)strtoul(argv[3],0,10);
    uint64_t seed=strtoull(argv[4],0,10);state=seed;assert(seed&&k>=1&&k<=15&&K>=1&&K<=3);
    size_t d=(size_t)1<<k,n=d*C,w=C*E,oldw=K*B,nn=n*E;
    F *raw=alloc(n*oldw,sizeof(F)),*old=alloc(n*oldw,sizeof(F)),*f=alloc(nn,sizeof(F));
    F *a=alloc(nn,sizeof(F)),*z=alloc(nn,sizeof(F)),*tmp=alloc(n*B,sizeof(F));
    F *tw=alloc(d/2,sizeof(F)),*otw=alloc(n/2,sizeof(F)),*phase=alloc(d,sizeof(F)),*scale=alloc(n,sizeof(F));
    size_t *rev=alloc(d,sizeof(size_t)),*orev=alloc(n,sizeof(size_t));F weights[3*B*E],basis[E][E]={{0}},itw[C/2];
    coefficient_weights(weights,K);if(K==1)make_basis(basis,weights);
    for(size_t i=0;i<n*oldw;i++)raw[i]=rnd();
    for(size_t i=0;i<n;i++)dot(f+i*E,raw+i*oldw,weights,K,E);
    if(K==1)for(size_t i=0;i<n;i++){F t=0;for(unsigned j=0;j<B;j++)t=add(t,mul(f[i*E+j],basis[j][E-1]));assert(t==f[i*E+E-1]);}
    F g=root(k),og=root(k+4),big=root(k+8),obig=root(k+9),ig=power(root(4),P-2);
    assert(power(obig,C)==power(big,8)&&power(og,C)==g);
    tw[0]=otw[0]=itw[0]=1;
    for(size_t i=1;i<d/2;i++)tw[i]=mul(tw[i-1],g);
    for(size_t i=1;i<n/2;i++)otw[i]=mul(otw[i-1],og);
    for(unsigned i=1;i<C/2;i++)itw[i]=mul(itw[i-1],ig);
    for(size_t i=0;i<d;i++)rev[i]=reverse(i,k);
    for(size_t i=0;i<n;i++)orev[i]=reverse(i,k+4);
    unsigned selected[3]={0,1,31};
    for(unsigned ci=0;ci<3;ci++){
        F oy=power(obig,selected[ci]),ny=power(big,8*selected[ci]),p=1;
        // Existing old codeword coset, outside timing (not a full old matrix).
        for(size_t i=0;i<n;i++,p=mul(p,oy))for(size_t j=0;j<oldw;j++)old[orev[i]*oldw+j]=mul(raw[i*oldw+j],p);
        fft(old,n,oldw,otw);
        phase[0]=1;for(size_t i=1;i<d;i++)phase[i]=mul(phase[i-1],ny);
        F yinv=power(oy,P-2),ginv=power(og,P-2),cinv=power(C,P-2);
        for(size_t i=0;i<d;i++,yinv=mul(yinv,ginv)){
            F s=cinv;for(unsigned v=0;v<C;v++,s=mul(s,yinv))scale[i*C+v]=s;
        }
        encode(f,a,tmp,d,C,B,rev,tw,phase,basis,0);oracle(f,a,d,w,g,ny);
        recover(z,old,weights,basis,scale,itw,d,K,E);assert(!memcmp(a,z,nn*sizeof(F)));
        if(K==1){recover(z,old,weights,basis,scale,itw,d,K,B);assert(!memcmp(a,z,nn*sizeof(F)));}
        // A, A/A, full old reuse, projection-only and joint (last two only K=1).
        unsigned methods=K==1?5:3;
        for(unsigned t=0;t<reps;t++){
            double ms[5]={0};
            for(unsigned j=0;j<methods;j++){
                unsigned id=(t+j)%methods;double start=now();
                if(id<2)encode(f,z,tmp,d,C,B,rev,tw,phase,basis,0);
                else if(id==2)recover(z,old,weights,basis,scale,itw,d,K,E);
                else if(id==3)encode(f,z,tmp,d,C,B,rev,tw,phase,basis,1);
                else recover(z,old,weights,basis,scale,itw,d,K,B);
                ms[id]=(now()-start)*1000;assert(!memcmp(a,z,nn*sizeof(F)));
            }
            printf("{\"log_degree\":%u,\"stripes\":%u,\"seed\":%" PRIu64 ",\"coset\":%u,\"repeat\":%u,\"a_ms\":%.6f,\"aa_ms\":%.6f,\"reuse_ms\":%.6f,\"projection_ms\":%.6f,\"joint_ms\":%.6f}\n",k,K,seed,8*selected[ci],t,ms[0],ms[1],ms[2],ms[3],ms[4]);
        }
    }
    free(raw);free(old);free(f);free(a);free(z);free(tmp);free(tw);free(otw);free(phase);free(scale);free(rev);free(orev);return 0;
}
