#pragma once
#define main enriched_main
#include "poisson.hpp"
#undef main

// Positive interval arithmetic at an internal scale 10^16.
// Subtraction is the positive part of the difference. Ordinary differences
// use this operator only when the exact result is nonnegative.
constexpr I Q=10000*U;
struct D {
 I l,h;
 D(I a=0):l(a),h(a){}
 D(I a,I b):l(a),h(b){assert(a>=0&&a<=b);}
 I low()const{return l/(Q/U);}
 I high()const{return (h+Q/U-1)/(Q/U);}
};
D convert(I u){return D(u*(Q/U));}
D operator+(D a,D b){return {a.l+b.l,a.h+b.h};}
D operator-(D a,D b){return {pos(a.l-b.h),pos(a.h-b.l)};}
D operator*(D a,D b){return {I(J(a.l)*b.l/Q),I((J(a.h)*b.h+Q-1)/Q)};}
D operator/(D a,D b){assert(b.l>0);return {I(J(a.l)*Q/b.h),I((J(a.h)*Q+b.l-1)/b.l)};}
I rootq(I x){assert(x>=0);I y=Q*sqrtl(R(x)/Q);while(J(y)*y>J(x)*Q)--y;while(J(y+1)*(y+1)<=J(x)*Q)++y;return y;}
D sqrtq(D x){return {rootq(x.l),rootq(x.h)+1};}
D expneg(D x){
 // exp(-x) from Taylor polynomial for exp(x). For x <= 4 the
 // omitted series is bounded by 4^33/33! * 34/30 < 10^-16.
 assert(x.h<=4*Q);
 D b=Q,s=Q;
 for(I i=1;i<=32;++i){b=b*(x/D(i*Q));s=s+b;}
 return D(Q)/D(s.l,s.h+1);
}
// integral of positive part of a decreasing affine function minus q on [0,1].
D ramp(I a,I b,I q){
 assert(a>=b);
 if(q>=a)return 0;
 if(q<=b)return D(a+b-2*q)/D(2*Q);
 return D(a-q)*D(a-q)/D(2*(a-b));
}
D ramp(D a,D b,D q){
 return {ramp(a.l,min(a.l,b.l),q.h).l,ramp(max(a.h,b.h),b.h,q.l).h};
}
struct Kernel{
 D r=Q,tail=Q,cost=D(7*Q)/D(3*Q);
 vector<pair<D,D>> tent;
 // G(p) = tail * K(r*p) + sum_w prob(w)*(1-p/w)_+.
 D integral(D p)const{
   if((p*r).l>=2*Q){
     D res=tail*D(4*Q)/D(3*Q)/r/r/p;
     for(auto [w,A]:tent)res=res+A*(w-p)*(w-p)/(D(2*Q)*w);
     return res;
   }
   assert((p*r).h<=2*Q);
   D res=tail*(D(2*Q)/r-p+r*p*p/D(6*Q));
   for(auto [w,A]:tent)res=res+A*(w-p)*(w-p)/(D(2*Q)*w);
   return res;
 }
 void lift(D rem){
   r=r*rem;
   for(auto& [w,A]:tent)w=w/rem;
 }
 void add(const Kernel& other,D factor){
   tail=tail+other.tail*factor;
   cost=cost+other.cost*factor;
   for(auto [w,A]:other.tent)tent.push_back({w,A*factor});
 }
};
Kernel compose(I z,I T,I W,I a,Kernel frozen={},Kernel active={}){
   constexpr int N=8;
   assert(0<T&&T<W&&W<=3*U/5&&a<=2*U);
   I t[N+2]={},p[N+1]={z};
   I h=divd(a,U-W);assert(h>z);
   for(int i=1;i<=N+1;++i)t[i]=T+((W-T)*(i-1))/N;
   for(int i=1;i<=N;++i){
     I u=(t[i]+t[i+1])/2;
     I frac=divd(dn(u-T,U-W),up(W-T,U-u));
     p[i]=z+dn(h-z,frac);assert(p[i]>p[i-1]);
   }
   D rem=convert(U-W);
   frozen.lift(rem);active.lift(rem);
   Kernel out;
   out.r=frozen.r;out.cost=out.tail=D(0);
   assert(frozen.r.l==active.r.l&&frozen.r.h==active.r.h);
   D L[N+1],s[N+2],w[N+1],frozenmass,activemass;
   for(int i=0;i<=N;++i){
     w[i]=convert(p[i]);
     L[i]=frozen.integral(w[i]);
     s[i]=expneg(w[i]*convert(t[i]));
   }
   for(int i=0;i<=N;++i){
     D d=convert(t[i+1]),b=expneg(w[i]*convert(W));
     D prob=i<N?expneg(d*(w[i+1]-w[i])):D(0);
     D e=b*(D(Q)-prob);
     out.tent.push_back({w[i],s[i]-s[i+1]-e});
     out.cost=out.cost+(s[i]*(D(Q)+convert(U-t[i])*w[i])-s[i+1]*(D(Q)+convert(U-t[i+1])*w[i])-e*(D(Q)+rem*w[i]))/D(2*Q);
     if(i<N){
       frozenmass=frozenmass+e;
       out.cost=out.cost+e*convert(W)*L[i]+b*prob*d*(L[i]-L[i+1]);
     }else{
       activemass=e;
       out.cost=out.cost+e*convert(W)*active.integral(w[i]);
     }
   }
   out.add(frozen,frozenmass);out.add(active,activemass);
   return out;
}
struct MarkBands{
 static constexpr int n=8;
 D s[n+2],d[n+1],w[n+1],e[n+1],corr[n+1],a[n+1],cost;
 D rem,len;
 MarkBands(I z,I T,I W,I top):rem(convert(U-W)),len(convert(W)){
   assert(0<T&&T<W&&W<=3*U/5&&top<=2*U);
   I t[n+2]={},p[n+1]={z};
   I h=divd(top,U-W);assert(h>z);
   for(int i=1;i<=n+1;++i)t[i]=T+((W-T)*(i-1))/n;
   for(int i=1;i<=n;++i){
     I u=(t[i]+t[i+1])/2;
     I frac=divd(dn(u-T,U-W),up(W-T,U-u));
     p[i]=z+dn(h-z,frac);assert(p[i]>p[i-1]);
   }
   for(int i=0;i<=n;++i){w[i]=convert(p[i]);s[i]=expneg(w[i]*convert(t[i]));}
   for(int i=0;i<=n;++i){
     d[i]=convert(t[i+1]);
     D b=expneg(w[i]*len),prob=i<n?expneg(d[i]*(w[i+1]-w[i])):D(0);
     e[i]=b*(D(Q)-prob);
     corr[i]=b*prob*d[i];
     a[i]=s[i]-s[i+1]-e[i];
     cost=cost+(s[i]*(D(Q)+convert(U-t[i])*w[i])-s[i+1]*(D(Q)+convert(U-t[i+1])*w[i])-e[i]*(D(Q)+rem*w[i]))/D(2*Q);
   }
 }
};
struct Counts{
 D p[7],moment[7];
 Counts(D lam,int last){
   p[0]=expneg(lam);
   D left=D(Q)-p[0],res=lam;
   for(int i=1;i<last;++i){
     moment[i]=lam*p[i-1];p[i]=moment[i]/D(i*Q);
     left=left-p[i];res=res-moment[i];
   }
   p[last]=left;moment[last]=res;
 }
};
// In fresh units at the block boundary, count observations immediately over
// the tested strip, and in a disjoint band above the likely selection.
Kernel adaptive(I z,I T,I W,I top,I v){
   constexpr int N=MarkBands::n;
   constexpr int L=2,H=5,M=9;
   MarkBands b(z,T,W,top);
   Kernel out;
   out.cost=b.cost;out.tail=D(0);
   for(int i=0;i<=N;i++)out.tent.push_back({b.w[i],b.a[i]});
   I W2=max(22*U/100,33*U/100-(v-U)*9/100);
   I W3=23*U/100;
   auto fr3=compose(183*U/100,U/20,W3,19*U/10);
   auto ac3=compose(201*U/100,U/40,W3,2*U);
   D Z=convert(z),lowend=D(216*Q/100)/b.rem;
   D highstart=D(265*Q/100)/b.rem,highend=D(515*Q/100)/b.rem;
   Counts wide(b.len*(highend-highstart),H);
   Kernel k[M]; D lowtop[M],widearea[M],rank[M],lag[M][N+1],weight[M];
   const int starts[M]={138,152,165,176,186,196,207,220,237};
   for(int j=0;j<M;++j){
      I x=max(starts[j]*U/100,up(z,U-W)+(j+1)*U/100000);
      I a=min(2*U,185*U/100+(x-170*U/100)*45/100);
      I t=max(U/100,12*U/100-x/24);
      k[j]=compose(x,t,W2,a,fr3,ac3);k[j].lift(b.rem);
      out.r=k[j].r;
      lowtop[j]=k[j].integral(lowend);
      widearea[j]=k[j].integral(highstart)-k[j].integral(highend);
      D c=k[j].tail*k[j].r/D(3*Q);
      for(auto [p,A]:k[j].tent)c=c+A/p;
      for(int i=0;i<=N;++i)lag[j][i]=k[j].integral(b.w[i]);
      rank[j]=D(Q)-c*Z+convert(v-U)*lag[j][0];
   }
   for(int i=0;i<=N;++i){
      int next=min(i+1,N);
      D span=lowend-b.w[next];
      Counts narrow(b.len*span,L);
      D base[M],ave1[M],ave2[M];
      for(int j=0;j<M;++j){
         D neararea=lag[j][next]-lowtop[j];
         D outside=lag[j][i]-neararea-widearea[j];
         base[j]=b.e[i]*(k[j].cost+b.len*outside)+b.corr[i]*(lag[j][i]-lag[j][next]);
         ave1[j]=b.e[i]*neararea/span;
         ave2[j]=b.e[i]*widearea[j]/(highend-highstart);
      }
      for(int l=0;l<=L;++l)for(int h=0;h<=H;++h){
         D prob=narrow.p[l]*wide.p[h],freq=b.e[i]*prob;
         D q1=narrow.moment[l]*wide.p[h],q2=narrow.p[l]*wide.moment[h];
         int arg=0;I best=LLONG_MAX;D cost;
         for(int j=0;j<M;++j){
            D price=prob*base[j]+q1*ave1[j]+q2*ave2[j];
            I score=(price+freq*rank[j]).h;
            if(score<best){best=score;cost=price;arg=j;}
         }
         weight[arg]=weight[arg]+freq;
         out.cost=out.cost+cost;
      }
   }
   // Associate knots from the third block with their common schedules.
   vector<pair<D,D>> common(k[0].tent.begin()+9,k[0].tent.end());
   for(auto& [p,A]:common)A=D(0);
   for(int j=0;j<M;++j){
     out.tail=out.tail+k[j].tail*weight[j];
     for(int i=0;i<9;i++)out.tent.emplace_back(k[j].tent[i].first,k[j].tent[i].second*weight[j]);
     for(int i=9;i<27;i++){
        auto [p,A]=k[j].tent[i];auto& [q,B]=common[i-9];
        assert(q.l==p.l&&q.h==p.h);B=B+A*weight[j];
     }
   }
   out.tent.insert(out.tent.end(),common.begin(),common.end());
   return out;
}

struct Records{
 I cL,costU;
 D r,tail,c,mu;
 vector<D> w,g,area;
 Records(I z,I T,I W,I a,I v){
   init(z,v==0?compose(z,T,W,a):adaptive(z,T,W,a,v));
 }
 Records(I z,Kernel out){init(z,std::move(out));}
 void init(I z,Kernel out){
   r=out.r;tail=out.tail;
   sort(out.tent.begin(),out.tent.end(),[](auto x,auto y){return x.first.l<y.first.l;});
   for(auto [p,A]:out.tent){
     assert(p.l>=z*(Q/U)&&(p*r).h<=2*Q);
     if(!w.empty())assert(p.l>=w.back().h);
     w.push_back(p);
     c=c+A/p;
     mu=mu+A*p/D(2*Q);
   }
   c=c+tail*r/D(3*Q);
   mu=mu+tail*D(2*Q)/r;
   cL=c.low();costU=out.cost.high();
   D mass,slope;
   g.resize(w.size());
   for(size_t i=w.size();i-->0;){
     D p=w[i],A=out.tent[i].second;
     g[i]=tail*(D(Q)-r*p/D(3*Q))+(mass-slope*p);
     mass=mass+A;slope=slope+A/p;
   }
   w.push_back(D(2*Q)/r);g.push_back(tail/D(3*Q));
   area.push_back(D(0));
   for(size_t i=1;i<w.size();i++)
     area.push_back(area.back()+(w[i]-w[i-1])*(g[i]+g[i-1])/D(2*Q));
 }
 I Lag(I x){return (mu+c*convert(x)*convert(x)/D(2*Q)-convert(x)).high();}
 D Psi(I x,int j,int m){
   if(!j)return mu+c*convert(x)*convert(x)/D(2*Q)-convert(x);
   D q(I(J(j)*Q/m),I((J(j)*Q+m-1)/m));
   D left=convert(x),a=D(Q)-c*left,res;
   if(q.l>=a.h)return res;
   res=(w[0]-left)*ramp(a,g[0],q);
   size_t k=0;
   while(k+1<w.size()&&g[k+1].l>=q.h)++k;
   res=res+(area[k]-q*(w[k]-w[0]));
   for(++k;k<w.size();k++){
     if(q.l>=g[k-1].h)return res;
     res=res+(w[k]-w[k-1])*ramp(g[k-1],g[k],q);
   }
   if(q.l>=g.back().h)return res;
   D f=D(Q)-sqrtq(q/g.back());
   return res+w.back()*g.back()*f*f;
 }

 // Arbitrary cut x, including heights above the first width.
 D PsiAt(I x,int j,int m){
   assert(x>=0&&j>=0&&j<=m&&m<=600);
   D p=convert(x),q(I(J(j)*Q/m),I((J(j)*Q+m-1)/m));
   if(p.h<=w[0].l)return Psi(x,j,m);
   if(p.l>=w.back().h){
     D k=tail*D(4*Q)/D(3*Q)/(r*p)/(r*p);
     if(k.h<=q.l)return 0;
     D f=D(Q)-sqrtq(q/k);
     return p*k*f*f;
   }
   D res;
   for(size_t i=1;i<w.size();i++){
      if(w[i].h<=p.l)continue;
      if(g[i-1].h<=q.l)return res;
      D length=w[i]-w[i-1];
      D width=w[i]-D(max(w[i-1].l,p.l),max(w[i-1].h,p.h));
      D height=g[i]+(g[i-1]-g[i])*width/length;
      res=res+width*ramp(height,g[i],q);
   }
   if(q.l>=g.back().h)return res;
   D f=D(Q)-sqrtq(q/g.back());
   D tailarea=w.back()*g.back()*f*f;
   return res+D((tailarea-(p-w.back())*g.back()).l,tailarea.h);
 }
 D LagAt(I x){return PsiAt(x,0,1);}
};
