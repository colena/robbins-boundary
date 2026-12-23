struct Forms{
 V v,w; int M; I A;
 Forms(I a,I c,int m,const V&n,int size):v(size),w(size),M(m/3),A(pos(a)){
    I B=pos(-a),mass=accumulate(n.begin(),n.end(),0LL),all=mass;
    assert(all<=U);J moment=0;int j=0;
    for(int i=0;i<size;i++){
      I t=A+i*U/m;
      while(j<(int)n.size()&&B*M+j*c<=t*M){
        mass-=n[j];moment+=J(n[j])*(B*M+j*c);++j;
      }
      I low=I(moment/(M*U));
      v[i]=low+dn(mass,t);
      w[i]=pos(dn(all-mass,t)-low-1);
      assert(v[i]>=0&&w[i]>=0&&max(v[i],w[i])<500*U);
    }
 }
 PairB eval(const V&p,I mu)const{
   DB low=0,save=0;assert(p.size()<=v.size());
   for(size_t i=0;i<p.size();i++){
      low+=DB(p[i])*w[i];save+=DB(p[i])*v[i];
   }
   I a=low/U,b=A+mu-I(save/U);
   assert(0<=a&&a<=b);
   return {a,b};
 }
};
V convolve(const V&p,const V&q){
 if(p.empty()||q.empty())return {};
 int len=p.size()+q.size()-1;
 vector<DB> w(len);
 for(int i=0;i<(int)q.size();i++)if(q[i]){
   for(int j=0;j<(int)p.size();j++) w[i+j]+=DB(q[i])*p[j];
 }
 V out(len);for(int k=0;k<len;k++)out[k]=w[k]/U;
 while(out.size()&&!out.back())out.pop_back();
 return out;
}
// Two ordinary coordinates, then an extended coordinate, selected by permutation.


struct Tail{
 D area;V pr;
 Tail(Records&g,I t,int m,int r){
   if(!r||t==U){pr={U};return;}
   D D0=g.w.back(),c=g.g.back(),tau=convert(t-U);
   // h=min(c,1/m), p0=D0 sqrt(c/h), p0*h=D0 sqrt(c*h)
   D cut(I(Q/m),I((Q+m-1)/m));
   D h(min(c.l,cut.l),min(c.h,cut.h)); assert(h.l>0);
   area=tau*D0*sqrtq(c*h);
   VD w(r+2);w[0]=area;
   int M=m*r;
   for(int i=1;i<r;i++){
     D q(I(J(i)*Q/M),I((J(i)*Q+M-1)/M));
     D f=D(Q)-sqrtq(q/h);
     w[i]=area*f*f;
   }
   V rates(r+1);
   for(int i=1;i<=r;i++)rates[i]=M*pos(w[i-1].low()+w[i+1].low()-2*w[i].high());
   I upper=M*(w[0].high()-w[1].low());
   V a=fast_dist(rates,upper,(2+int(area.high()/U))*M);
   pr.resize(a.size()/r+2);
   for(size_t i=0;i<a.size();++i){
     pr[i/r]+=a[i]*(r-i%r)/r;pr[i/r+1]+=a[i]*(i%r)/r;
   }
   while(pr.size()>1&&!pr.back())pr.pop_back();
   assert(accumulate(pr.begin(),pr.end(),0LL)<=U);
 }
};
// All floating sums in the contractions are nonnegative and rounded down.
// The positive affine terms have upward integer enclosures.
using Vec=vector<double>;
struct Dist{
 int start=0;
 Vec a;
 int len()const{return int(a.size());}
 int end()const{return start+len();}
 void trim(){
    while(a.size()&&a.back()<1.e-18)a.pop_back();
    int k=0;while(k<len()&&a[k]<1.e-18)k++;
    if(k){start+=k;a.erase(a.begin(),a.begin()+k);}
    if(!len())start=0;
 }
 Dist(){}
 Dist(const V&q){
    for(I p:q)a.push_back(double(p)/double(U));
    trim();
 }
};
Dist times(const Dist &x,const Dist &y){
 Dist z;
 if(!x.len()||!y.len())return z;
 z.start=x.start+y.start;
 z.a.resize(x.len()+y.len()-1);
 for(int j=0;j<y.len();j++){
    double p=y.a[j];if(!p)continue;
    for(int k=0;k<x.len();k++)z.a[j+k]+=p*x.a[k];
 }
 z.trim();
 return z;
}
struct LawR{Dist d; I p,mu;}; // upper mass and upper first moment
struct BandR{
 vector<LawR> laws;
 int maxend=0;
 void add(const Dist &x, PairB prob,I mean){
    Dist p=x;
    for(double &a:p.a)a*=double(prob.lo)/U;
    p.trim();maxend=max(maxend,p.end());
    laws.push_back({move(p),prob.hi,up(prob.hi,mean)});
 }
 BandR(Grid& grid, Records*g,V cuts,int idx,I l,int cap,bool split){
   I a=cuts[idx],b=cuts[idx+1],w=b-a;
   auto all=grid.single(idx,l);
   int m=grid.m;auto v=all.intensity;
   Dist unit(V{U}),one(all.p);
   vector<Dist> bin;
   V means;
   int q=split?4:2;
   assert(w%q==0);
   for(int i=0;i<q;i++){
     VD h(m+2);
     I t=a+i*(w/q);
     for(int j=0;j<=m;j++) h[j]=psi(*g,t,j,m)-psi(*g,t+w/q,j,m);
     int mask=1<<idx;
     h.swap(grid.omit[mask]);grid.widths[mask]=w/q;
     auto res=grid.single(idx,l);
     h.swap(grid.omit[mask]);grid.widths[mask]=w;
     bin.emplace_back(res.p);means.push_back(res.mean);
   }
   PairB prob=prob0(v.lo,v.hi);
   // Keep 24 places for Poisson probabilities at large intensities.
   bool wide=(l>=8*U);
   J pl=0,ph=0;
   auto get=[&](){return PairB{I(pl/U),I((ph+U-1)/U)};};
   if(wide){
     assert(v.hi<=28*U);
     PairB q0=prob0(v.lo/2,(v.hi+1)/2);
     pl=J(q0.lo)*q0.lo;ph=J(q0.hi)*q0.hi;prob=get();
   }
   auto advance=[&](int n){
     if(wide){
         assert(ph<=J(2*U)*U);
         pl=pl*v.lo/(n*U); ph=(ph*v.hi+n*U-1)/(n*U);prob=get();
     }else{
         prob=prod(prob,v);prob={prob.lo/n,(prob.hi+n-1)/n};
     }
   };
   I left=U,old=U;
   Dist sum=unit;
   for(int n=0;n<cap;n++){
     old=left;left-=prob.lo;assert(left>=0);
     if(n==1 || (split && n>=2 && n<=3)){
       auto visit=[&](auto&&self,int k,int j,int run,int mult,const Dist&z,I mu)->void{
          if(!k){
             int ratio=1;for(int i=0;i<n;i++)ratio*=q;
             PairB mass={prob.lo*mult/ratio,(prob.hi*mult+ratio-1)/ratio};
             add(z,mass,mu);return;
          }
          for(int u=j;u<q;u++){
             int reps=u==j?run+1:1;
             int d=mult*(n-k+1);assert(d%reps==0);
             self(self,k-1,u,reps,d/reps,times(z,bin[u]),mu+means[u]);
          }
       };
       visit(visit,n,0,0,1,unit,0);
     }else add(sum,prob,n*all.mean);
     sum=times(sum,one);
     advance(n+1);
   }
   // Unconditional upper moments in the last count class. Compute its
   // subprobability by adding positive terms, keeping arbitrary finite prefixes.
   Dist tail;
   I mass=left,moment=up(up(old,v.hi),all.mean);
   for(int n=cap;n<=74&&prob.lo&&sum.len();++n){
      if(tail.end()<sum.end())tail.a.resize(sum.end());
      for(int k=0;k<sum.len();k++)tail.a[sum.start+k]+=(double(prob.lo)/U)*sum.a[k];
      advance(n+1);
      if(prob.lo)sum=times(sum,one);
   }
   tail.trim();maxend=max(maxend,tail.end());
   laws.push_back({move(tail),mass,moment});
   assert(maxend>0&&maxend<10000);
 }
};
// Two reports, zero or at least one frozen predecessor. The grid cannot round
// a positive frozen height to zero on the panels used here.
struct Neg{
 V q[2];I p[2];
 Neg(I l,I v,I B,I y,I x,int m){
   int lim=12+8*v/U;
   LowData lo(l,v,B,y,x,m,lim,false);
   int M=m/3;
   auto b=below(l,B,y,M,false);
   V earlier=fast_dist(b.v,b.mass,M*lim);earlier[0]=0;
   while(!earlier.empty()&&!earlier.back())earlier.pop_back();
   q[0]=lo.rest.pr;for(I &a:q[0])a=dn(a,lo.empty.lo);
   q[1]=convolve(earlier,lo.rest.pr);
   p[0]=lo.empty.hi;p[1]=U-lo.empty.lo;
 }
};
struct Mixed{
 Vec val[2];I aff[2]={},coef[2]={};
 Mixed(int size){for(auto& a:val)a.resize(size);}
 void update(Grid& g,I v,I l,int d,const Neg& n,int N,const Tail&tiny,I scale){
    int m=g.m;
    VD h(m+2);
    for(int j=0;j<=m;j++)h[j]=convert(v-U)*g.base[d][j]-convert(l-U)*g.omit[7][j];
    I mu=h[0].high();h[0]=h[0]-tiny.area;
    V rates(m+1);
    for(int j=1;j<=m;j++)rates[j]=m*pos(h[j-1].low()+h[j+1].low()-2*h[j].high());
    I upper=m*(h[0].high()-h[1].low());
    V cp=fast_dist(rates,upper,N*m);Dist law=times(Dist(cp),Dist(tiny.pr));
    int size=val[0].size();
    for(int u=0;u<2;u++){
       int L=size+law.end();
       Forms form(g.fixedPart[d],g.c[d],m,n.q[u],L);
       I w=up(n.p[u],scale);
       aff[u]+=up(w,form.A+mu);coef[u]+=w;
       if(n.q[u].empty())continue;
       Vec a(L);
       for(int k=0;k<L;k++)a[k]=double(form.v[k])/U;
       for(int j=0;j<law.len();j++){
          double factor=law.a[j]*(double(scale)/U);
          const double* in=a.data()+law.start+j;
          double* out=val[u].data();
          for(int k=0;k<size;k++)out[k]+=factor*in[k];
       }
    }
 }
};
void slide(const Vec &a,const Dist &x,Vec &b,int size){
 assert(x.end()+size<=int(a.size()));
 b.assign(size,0.);
 for(int j=0;j<x.len();j++){
    double p=x.a[j];const double* f=a.data()+x.start+j;
    for(int i=0;i<size;i++)b[i]+=p*f[i];
 }
}
double inner(const Vec &a,const Dist &x){
 assert(x.end()<=int(a.size()));
 const double *f=a.data()+x.start;
 double b=0.;
 for(int i=0;i<x.len();i++)b+=f[i]*x.a[i];
 return b;
}
