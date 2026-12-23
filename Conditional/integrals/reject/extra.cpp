#include "kernel.hpp"
#include "fast.hpp"
using VD=vector<D>;
constexpr int maxbits=3;
struct PairB{I lo,hi;};
PairB diff(PairB a,PairB b){
 assert(a.hi>=b.lo);
 return {pos(a.lo-b.hi),a.hi-b.lo};
}
PairB prod(PairB a,PairB b){return {dn(a.lo,b.lo),up(a.hi,b.hi)};}
PairB prob0(I lo,I hi){
 assert(hi>=lo);
 auto calc=[](I x){
   D p=convert(x);
   int k=0;while(p.h>4*Q){p=p/D(2*Q);++k;}
   D f=expneg(p);
   for(int j=0;j<k;j++)f=f*f;
   return f;
 };
 return {calc(hi).low(),calc(lo).high()};
}
struct Law{
 V pr; PairB ex;
 Law(){}
 Law(Rate &a,int n){
   pr=fast_dist(a.v,a.mass,n);
   while(pr.size()>1&&!pr.back())pr.pop_back();
   ex=prob0(accumulate(a.v.begin(),a.v.end(),0LL),a.mass);
 }
};
Rate below(I v,I B,I x,int M,bool ref){
  if(ref){
    Rate n=low(v,B,M*3,3),p(M*3);
    highpair(n,p,x,B,v,3*M);
    return n;
  }
  auto n=low(v,B,M*2,2); n.v.resize(3*M+1);
  assert(x<=3*U&&x>=B);
  for(int j=B*M/U;j<3*M;j++){
    I p=max(B,j*U/M),q=min(x,(j+1)*U/M);
    if(q<=p)continue;
    I mass=dn(v-U,q-p),hi=up(v-U,q-p);
    I mean=dn(mass,(p+q)/2),top=up(hi,(p+q+1)/2);
    n.v[j]+=pos((j+1)*mass-M*top);n.v[j+1]+=pos(M*mean-j*hi);n.mass+=hi;
  }
  return n;
}
struct LowData{
 Law total,rest;PairB empty;int M;
 LowData(I l,I v,I B,I y,I x,int m,int N,bool ref):M(m/3){
   auto a=below(v,B,x,M,ref),b=below(l,B,y,M,ref);
   auto k=accumulate(b.v.begin(),b.v.end(),0LL);
   assert(k<=b.mass&&U/M<=divd(174*U/100,v));
   empty=prob0(k,b.mass);total=Law(a,N*M);
   for(int j=1;j<=3*M;j++)a.v[j]=pos(a.v[j]-b.v[j]-(b.mass-k));
   a.mass-=k;rest=Law(a,N*M);
 }
};
// Positive-part expectation between lower and upper bounds for the
// SAME rounded law. Heights and probabilities use units 10^-12.
PairB price(I a,I c,int m,const V &p,I mean,const V &n){
 int M=m/3; I A=pos(a),B=pos(-a),mass=accumulate(n.begin(),n.end(),0LL),all=mass;
 I val=0,bot=0;J moment=0;int j=0;
 for(int i=0;i<(int)p.size();++i)if(p[i]){
   I t=A+i*U/m;
   while(j<(int)n.size()&&B*M+j*c<=t*M){
     mass-=n[j];moment+=J(n[j])*(B*M+j*c);++j;
   }
   I low=I(moment/(M*U));
   val+=dn(p[i],low+dn(mass,t));
   bot+=dn(p[i],pos(dn(all-mass,t)-low-1));
 }
 assert(A+mean-val>=bot);
 return {bot,A+mean-val};
}
// tail integral from x, for old marks above each conditioning window
D psi(Records &g,I x,int j,int m){
  if(convert(x).h<=g.w.front().l)return g.Psi(x,j,m);
  D p=convert(x),q(I(J(j)*Q/m),I((J(j)*Q+m-1)/m));
  D end=g.w.back(),k=g.g.back();
  if(p.l>=end.h){
    D a=k*end*end/p/p;if(q.l>=a.h)return 0;
    D f=D(Q)-sqrtq(q/a);return p*a*f*f;
  }
  auto it=lower_bound(g.w.begin(),g.w.end(),p,[](D w,D x){return w.h<=x.l;});
  int i=it-g.w.begin();assert(i>0);
  D left=g.w[i]; D height=g.g[i]+(g.g[i-1]-g.g[i])*(left-p)/(left-g.w[i-1]);
  D result=(left-p)*ramp(height,g.g[i],q);
  if(q.l>=g.g[i].h)return result;
  int j0=i;
  while(j0+1<(int)g.w.size()&&g.g[j0+1].l>=q.h)j0++;
  result=result+(g.area[j0]-g.area[i]-q*(g.w[j0]-g.w[i]));
  for(++j0;j0<(int)g.w.size();++j0){
    if(q.l>=g.g[j0-1].h)return result;
    result=result+(g.w[j0]-g.w[j0-1])*ramp(g.g[j0-1],g.g[j0],q);
  }
  if(q.l>=k.h)return result;
  D f=D(Q)-sqrtq(q/k),tailarea=end*k*f*f;
  return result+D((tailarea-(p-end)*k).l,tailarea.h);
}
D refpsi(I x,int j,int m){
 D p=convert(x),q(I(J(j)*Q/m),I((J(j)*Q+m-1)/m));
 D a= D(Q)/D(3*Q),s= D(2*Q),b;
 if(p.l<s.h)b=(s-p)*ramp(D(Q)-p/D(3*Q),a,q);
 else{a=D(4*Q)/D(3*Q)/p/p;s=p;}
 if(q.l>=a.h)return b;
 D f=D(Q)-sqrtq(q/a);return b+s*a*f*f;
}
struct Grid{
 int m,nb,len; I y,z,cost,c[2],lag[2],fixedPart[2]; VD base[2],omit[1<<maxbits]; V widths;
 Grid(Records*g,I yy,I zz,int mm,V cuts):m(mm),nb(cuts.size()-1),len(1<<nb),y(yy),z(zz){
   assert(cuts.front()==z&&nb>0&&nb<=maxbits);
   cost=g?g->costU:(7*U+2)/3;
   auto eval=[&](I x){
     VD r(m+2);for(int j=0;j<=m;j++)r[j]=g?psi(*g,x,j,m):refpsi(x,j,m);
     return r;
   };
   for(int d:{0,1}){
     
     I x=d?z:y;
     base[d]=eval(x); lag[d]=base[d][0].high();
     c[d]=g?g->cL:U/3; fixedPart[d]=g?cost-dn(c[d],x)-x:cost+Ku(x)-U-x;
   }
   vector<VD> p={base[1]};
   for(int i=1;i<=nb;i++)p.push_back(eval(cuts[i]));
   for(int v=0;v<len;v++){
     I L=0;omit[v].resize(m+2);
     for(int i=0;i<nb;i++)if(v&(1<<i)){
       L+=cuts[i+1]-cuts[i];
       for(int j=0;j<=m;j++)omit[v][j]=omit[v][j]+(p[i][j]-p[i+1][j]);
     }
     widths.push_back(L);
   }
 }
 struct Single{V p; I mean; PairB intensity;};
 Single single(int i,I l){
   I w=widths[1<<i]; auto& h=omit[1<<i];
   V p(m+1);
   p[0]=divd(pos(w-m*pos(h[0].high()-h[1].low())),w);
   for(int j=1;j<=m;j++)p[j]=divd(m*pos(h[j-1].low()+h[j+1].low()-2*h[j].high()),w);
   assert(accumulate(p.begin(),p.end(),0LL)<=U);
   while(p.size()>1&&!p.back())p.pop_back();
   return {p,divu(h[0].high(),w),{dn(l-U,w),up(l-U,w)}};
 }
};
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
     if(n==1 || n==2 || (split && n>=2 && n<=4)){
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

I refmean(I v,I x){
 I corr=0;
 for(auto b:bands)if(v>b.l)corr+=dn(dn(b.B,b.B),min(b.h,v)-b.l)/6;
 return 4*U/3+Kd(x)-x+dn(v-U,2*U-x)+divd(corr,v);
}
map<pair<I,int>,Records> library;
void load(string name,int upper,int shift){
 ifstream f(name); I z,l,h,a,b;int id;
 while(f>>z>>id>>l>>h>>a>>b){
    Kernel g;g.r=convert(28*U/100);g.cost=D(l,h);g.tail=D(a,b);
    for(int j=0;j<=upper;j++){I w;f>>w>>l>>h;assert(f);g.tent.emplace_back(D(w),D(l,h));}
    I mass=0;
    for(auto& entry:g.tent){entry.second=D(entry.second.l);mass+=entry.second.l;}
    assert(mass<=Q&&a<=Q-mass);
    g.tail=D(Q-mass);
    auto key=make_pair(z,id+shift);auto pos=library.emplace(key,Records(z,g)); assert(pos.second);
 }
 assert(f.eof()&&!library.empty());
}

#include "decision.inc"
void store(Problem&task,int t,BandR&a,BandR&b,BandR&c,Mixed&mix){
  Vec work,innerwork;int ix=0;
  for(int j=0;j<2;j++)for(auto&x:a.laws){
    slide(mix.val[j],x.d,work,b.maxend+c.maxend);
    I factor=up(mix.coef[j],x.p),base=up(mix.aff[j],x.p)+up(mix.coef[j],x.mu);
    for(auto &y:b.laws){
       slide(work,y.d,innerwork,c.maxend);
       I A=up(base,y.p)+up(factor,y.mu),B=up(factor,y.p);
       I* val=task.start(ix++,t);
       for(auto &z:c.laws){
          I charge=up(A,z.p)+up(B,z.mu);
          I save=I(inner(innerwork,z.d)*double(U));
          assert(save>=0&&charge>=save&&charge<100*U);
          *val++=charge-save;
       }
    }
  }
  assert(ix==task.size);
}
Result row(I l,I h,I B,int m,int F,int axis,int r){
 assert(m%3==0&&U%(m/3)==0&&U%F==0&&l>=U&&h<=16*U);
 I du=divu(up(B+U,h-l),12*l),dd=divd(dn(B+U,h-l),12*h);
 for(int j=0;j<3;j++)dd=dn(dd,divd(l,h));
 auto chord=[&](I a,I b,I w)->I{
   return (a+b+(a+b>0))/2+up(du,pos(a-b))-dn(dd,pos(b-a))+(up(up(h-l,h-l),w)+5)/6;
 };
 Result tot{};
 int N=7+3*(h/U);
 I v=(l+h)/2;
 for(int part=0;part<2;++part){
   I y=part?2*U:B,end=part?5*U/2:2*U;bool neg=!part;
   auto rc=[&](I x){return chord(latept(l,l,B,x,m,neg),latept(h,h,B,x,m,neg),2*U+divu(B,2*dn(l,l)));};
   I last=rc(y);
   while(y<end){
     I z=min(end,y+U/F),now=rc(z);
     V cuts={z,z+40*U/100,z+115*U/100,z+3*U};
     vector<Neg> lows;
     for(I t:{l,h})for(I x:{y,z})lows.emplace_back(l,t,B,y,x,m);
     I err=0;
     #include "menu.inc"
     vector<Records*> rules;
     for(int num:ids)if(library.count({z,num}))rules.push_back(&library.at({z,num}));
     assert(rules.size()>0);
     int i0=axis==0?1:0,i1=3-axis-i0;
     int cap[3]={4,5,6};
     if(l>=2*U){cap[1]=6;cap[2]=9;}
     if(l>=4*U){cap[0]=6;cap[1]=9;cap[2]=13;}
     if(l>=8*U){cap[0]=8;cap[1]=13;cap[2]=20;}
     assert(cap[axis]>=5);
     Problem task(rules.size(),70+cap[axis]-4,2*(cap[i0]+4)*(cap[i1]+4));
     int used=0;
     for(auto g:rules){
        Grid cell(g,y,z,m,cuts);
        BandR a(cell,g,cuts,i0,l,cap[i0],false),b(cell,g,cuts,i1,l,cap[i1],false),c(cell,g,cuts,axis,l,cap[axis],true);
        assert(int(c.laws.size())==task.width);
        Mixed law(a.maxend+b.maxend+c.maxend);
        int j=0;
        for(I t:{l,h}){
          Tail tail(*g,t,m,r);
          for(int d:{0,1}){
            law.update(cell,t,l,d,lows[j],N,tail,t==l?U/2+du:U/2-dd);j++;
          }
        }
        store(task,used++,a,b,c,law);
        err=max(err,max(up(y-divd(B,h),cell.lag[0]),up(z-divd(B,h),cell.lag[1])));
     }
     I shift=2*chord(0,0,divu(B,2*dn(l,l))+err);
     if(neg)for(I x:{y,z})shift+=chord(-refmean(l,x),-refmean(h,x),0);
     auto choice=task.go(shift);
     for(int i=0;i<cols;i++){
       I a=min(now+last,choice[i]);
       tot[i]+=a<0?-dn(z-y,-a)/2:(up(z-y,a)+1)/2;
     }
     last=now;y=z;
   }
 }
 return tot;
}
int main(){
 static_assert(numeric_limits<double>::is_iec559);
 int status=fesetround(FE_DOWNWARD);
 assert(!status&&fegetround()==FE_DOWNWARD);
 volatile double a=1.,b=10.;double c=a/b;assert(c<0.1);
 load("../shared/conditional.txt",15,0);load("../shared/plans.txt",16,50);load("../shared/deep.txt",15,100);
 int k;cin>>k;while(k--){Band p;cin>>p.l>>p.h>>p.B;bands.push_back(p);}
 I l,h,B;int m,F,i,r;
 while(cin>>l>>h>>B>>m>>F>>i>>r){
    auto t=row(l,h,B,m,F,i,r);
    assert(t[0]>=max(t[1],t[2])&&min(t[1],t[2])>=t[3]&&min(t[2],t[3])>=t[4]&&t[4]>=t[5]);
    cout<<l<<' '<<h<<' '<<B;for(auto v:t)cout<<' '<<v;
    cout<<endl;
 }
}

