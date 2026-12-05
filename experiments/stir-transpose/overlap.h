// A cyclic block computes only the coefficients that cannot receive wraparound.
// DIF/DIT share bit-reversed spectra. Normalization is folded into each filter.
static void fft_dif(const FFT *f,uint32_t *x){
 for(size_t s=f->n;s>=2;s/=2){size_t h=s/2,stride=f->n/s;for(size_t i=0;i<f->n;i+=s)for(size_t j=0;j<h;j++){uint32_t a=x[i+j],b=x[i+h+j];x[i+j]=ac(a,b);x[i+h+j]=mc(sc(a,b),f->fw[j*stride]);}}
}
static void fft_dit_back(const FFT *f,uint32_t *x){
 for(size_t s=2;s<=f->n;s*=2){size_t h=s/2,stride=f->n/s;for(size_t i=0;i<f->n;i+=s)for(size_t j=0;j<h;j++){uint32_t a=x[i+j],b=mc(x[i+h+j],f->bw[j*stride]);x[i+j]=ac(a,b);x[i+h+j]=sc(a,b);}}
}
static void conv_save(const uint32_t *in,size_t n,const uint32_t *filters,size_t width,size_t F,uint32_t *out){
 assert(n>0&&width>0&&width<=n);
 if(n<=128||width<=3){conv_many(in,n,filters,width,F,out);return;}
 unsigned k=logceil(min(n+width-1,4*width));FFT plan=fft_plan(k);size_t L=plan.n,B=L-width+1;
 uint32_t *H=alloc(F*L,sizeof(uint32_t)),*X=alloc(L,sizeof(uint32_t)),*Y=alloc(L,sizeof(uint32_t));
 for(size_t f=0;f<F;f++){memcpy(H+f*L,filters+f*width,width*sizeof(uint32_t));fft_dif(&plan,H+f*L);for(size_t j=0;j<L;j++)H[f*L+j]=mc(H[f*L+j],plan.inv);}
 for(size_t b=0;b<n;b+=B){size_t take=min(B,n-b),prefix=min(b,width-1);memset(X,0,L*sizeof(uint32_t));memcpy(X+width-1-prefix,in+b-prefix,(prefix+take)*sizeof(uint32_t));fft_dif(&plan,X);
  for(size_t f=0;f<F;f++){for(size_t j=0;j<L;j++)Y[j]=mc(X[j],H[f*L+j]);fft_dit_back(&plan,Y);memcpy(out+f*n+b,Y+width-1,take*sizeof(uint32_t));}}
 free(H);free(X);free(Y);fft_free(&plan);
}
