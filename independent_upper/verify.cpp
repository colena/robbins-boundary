// Independent upward Poisson rank calculation. 64-bit Linux and GCC.
#ifdef NDEBUG
#error Assertions required
#endif
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using T=__uint128_t;
const int S=50; const U Q=1UL<<S,P=1UL<<59;
inline U rnd(T x){assert((x>>S)<UINT64_MAX);return (x+Q-1)>>S;}
inline U mul(U x,U a){return rnd(T(x)*a);}
inline void add(U &a,U v){assert(a<=UINT64_MAX-v);a+=v;}
constexpr int MAX=5;
int A,H0,J,parts,cap;
struct M{U p,n,d,x[MAX],hinge[MAX];};
inline M scale(const M&m,U t){M z;z.p=mul(m.p,t);z.n=mul(m.n,t);z.d=mul(m.d,t);
 for(int i=0;i<MAX;i++){z.x[i]=mul(m.x[i],t);z.hinge[i]=mul(m.hinge[i],t);}return z;}
struct Entry {U key;M m;};
struct Table{
 vector<Entry>a;vector<int>idx;
 static unsigned mix(U k){k^=k>>30;k*=0xbf58476d1ce4e5b9UL;k^=k>>27;k*=0x94d049bb133111ebUL;k^=k>>31;return k;}
 int spot(U k){auto n=idx.size()-1;int i=mix(k)&n;while(idx[i]!=-1 && a[idx[i]].key!=k)i=(i+1)&n;return i;}
 void clear(){a.clear();fill(idx.begin(),idx.end(),-1);}
 void put(U key,const M&m){
 if(!m.p)return;
 if(2*a.size()>=idx.size()){idx.assign(max<size_t>(512,idx.size()*2),-1);int i=0;for(auto &r:a)idx[spot(r.key)]=i++;}
 int h=spot(key);int v=idx[h];
 if(v<0){idx[h]=a.size();a.push_back({key,m});}
 else{auto&x=a[v].m;add(x.p,m.p);add(x.n,m.n);add(x.d,m.d);for(int i=0;i<MAX;i++){add(x.x[i],m.x[i]);add(x.hinge[i],m.hinge[i]);}}
 }
};
inline int ac(U key,int i){return (key>>(5*i))&31;}
inline int hi(U key,int i){return (key>>(5*MAX+6*i))&63;}
inline constexpr U mark(int i){return 1UL<<(5*i);}
inline constexpr U hmark(int i){return 1UL<<(5*MAX+6*i);}
inline U read(){U p;cin>>p;assert(cin);return p;}
inline double dd(){double p;cin>>p;assert(cin);return p;}
struct Cut{U len,sec,low,base,reject,mom,coeff[MAX];};
int j,a,r,H,B;
double L,W,u[MAX+1],g[5],R,v,disc,labels;
U hk[5],kp,kn,kd,kx[MAX],ky[MAX],tail[9],timeQ[9][10],go[9],width[MAX],mid[MAX],highW[4];
double timeT[9];
Cut cuts[MAX][33];
struct Signal{U prob,coef;};
Signal hb[253][4],po[10][5];
U dh[10][4][2],golo[8],totalGain=0,stageGain=0;
struct Beta{U z[MAX][33];U c,n,d,t[MAX],a[MAX],h[4],g0[2][MAX],g1[2][MAX];};
int extraC[10][MAX+4];
Beta bills[10][9],alt[10][9][2],altend[2];
U sw=0,exits=0;
void readalt(Beta &x,int k){
 x.c=read();x.n=read();x.d=read();for(int i=0;i<a;i++)x.t[i]=read(); for(int i=0;i<a;i++)x.a[i]=read();
 for(int i=0;i<H;i++)x.h[i]=read();
 if(k)for(int i=r;i<a;i++)for(int t=0;t<=parts;t++)x.z[i][t]=read();
}
U exitprice(U key,const M&m,const Beta &b){
 T s=T(m.p)*b.c+T(m.n)*b.n+T(m.d)*b.d;
 for(int i=r;i<a;i++)s+=T(m.p)*b.t[i]*ac(key,i)+T(m.x[i])*b.a[i];
 for(int i=0;i<H;i++)s+=T(m.p)*b.h[i]*hi(key,i);
 return rnd(s);
}
U bestexit(U key,const M&m,U base,const Beta *x){
 U best=min({base,exitprice(key,m,x[0]),exitprice(key,m,x[1])});
 add(exits,base-best);
 return best;
}
struct Rank{
 U len,sec,rej,excess,mom,virtualmom;
};
Rank ranks[MAX][32][32],expanded[MAX];
U propQ(U a,U b){return (Q*a+b-1)/b;}
void make_ranks(){
 for(int i=r;i<a;++i)for(U n=1;n<=31;++n)for(U q=1;q<=n;++q){
  U w=width[i],b=propQ(q,n+1),d=propQ(q*(q-1),2*(n+1)),e=propQ(q*(q+1),2*(n+1)*(n+2));
  U left=cuts[i][0].len;
  auto&v=ranks[i][n][q];v.len=mul(w,b);v.sec=mul(v.len,left)+mul(mul(w,w),e);
  v.excess=mul(w,d);
  v.rej=mul(w,propQ(n+1-q,n+1));v.virtualmom=mul(w,propQ(n+1-q,2));
  v.mom=mul(w,Q/2+e-Q*q/(n+1));
  if(n==1){
   auto&x=expanded[i];
   x.len=mul(w,propQ(3,4));x.sec=mul(x.len,left)+mul(mul(w,w),propQ(7,24));
   x.excess=mul(w,Q/2);x.rej=mul(w,Q/4);x.mom=mul(w,propQ(1,24));
  }
 }
}

void readstage(){
 assert((int)read()==j);a=read();r=read();H=read();B=read();
 assert(H<=4&&H>0&&0<=r&&r<a&&a<=A&&B<10);
 L=dd();W=dd();for(int i=0;i<=A;i++)u[i]=dd();for(int i=0;i<=H;i++)g[i]=dd();
 for(int i=0;i<H;i++)hk[i]=read();kp=read();kn=read();kd=read();
 for(int i=0;i<a;i++)kx[i]=read(),ky[i]=read();
 for(int k=0;k<cap;k++){tail[k]=read();read();timeT[k]=dd();
 for(int m=0;m<B;m++)go[k]=read(),timeQ[k][m]=read();}
 for(int k=0;k<cap;k++)golo[k]=read();
 for(auto&z:altend)readalt(z,0);
 for(int m=0;m<B;m++)for(int k=0;k<=cap;k++){auto&x=bills[m][k];
 if(!k){
   for(auto&h:po[m])h={read(),read()};
   for(int i=0;i<H;i++)dh[m][i][0]=read(),dh[m][i][1]=read();
 }
 x.c=read();x.n=read();x.d=read();for(int i=0;i<a;i++)x.t[i]=read(); for(int i=0;i<a;i++)x.a[i]=read();
 for(int i=0;i<H;i++)x.h[i]=read();
 if(k)for(int i=r;i<a;i++)for(int t=0;t<=parts;t++)x.z[i][t]=read();
 for(auto&z:alt[m][k])readalt(z,k);
 for(int z=0;z<2;z++)for(int i=0;i<a;i++)x.g0[z][i]=read(),x.g1[z][i]=read();
 if(k==cap)for(int i=0;i<a+H;i++)extraC[m][i]=read();
 }
 for(int i=0;i<a;i++)width[i]=read(),mid[i]=read();
 for(int i=0;i<H;i++)highW[i]=read();
 for(int i=r;i<a;i++)for(int k=0;k<=parts;k++){
 auto& c=cuts[i][k];c.len=read();c.sec=read();c.low=read();c.base=read();c.reject=read();c.mom=read();
 for(int t=0;t<i;t++)c.coeff[t]=read();}
}
U beta(U key,const M&m){
 T s=T(m.p)*kp+T(m.n)*kn+T(m.d)*kd;
 for(int i=r;i<a;i++)s+=T(m.p)*kx[i]*ac(key,i)+T(m.x[i])*ky[i];
 for(int i=0;i<H;i++)s+=T(m.p)*hk[i]*hi(key,i);
 return rnd(s);
}
inline double K(double x){return x<=2?1-x/3:4/(3*x*x);}
map<double,array<double,41>> predictions;
double sav(double v,double x){
 auto it=predictions.lower_bound(v);
 if(it==predictions.end())--it;
 return clamp(disc*it->second[clamp(int((x-1.35)*25+.5),0,40)],0.,.16);
}
#include "fit.hpp"
struct Guide{
 Model model;
 double q,c,adj[MAX],high[4],ka[MAX];
 Guide(int l,int k){
 q=1-l*(1-1/R)/B-timeT[k];
 model.setup(q);
 c=4./3+4*(v-q)/(3*q*q*W);
 for(int i=0;i<H;i++)high[i]=4/(3*q*q*g[i]*g[i+1]);
 for(int i=r;i<a;i++)ka[i]=K(q*(u[i]+u[i+1])/2),adj[i]=sav(v/q,q*(u[i]+u[i+1])/2);
 }
 pair<int,int> decide(U key,const M&m)const{
 double inv=1./m.p;
 double candidate[MAX];model.get(key,m,inv,adj,candidate);
 double h=c-q*L/3*((double(m.n)-m.d)*inv);
 for(int i=r;i<a;i++)if(int n=ac(key,i)){ double mean=u[i+1]-(u[i+1]-u[i])*m.x[i]*inv/n; h+=n*K(mean*q); }
 for(int i=0;i<H;i++)h+=hi(key,i)*high[i];
 for(int i=r;i<a;i++){
  int n=ac(key,i);
  if(n){
   double G=(1+h-candidate[i]+ka[i]-q*u[i])/(1+q*(u[i+1]-u[i])/(n+2))-1;
   if(G<=0)return {i,0};
   if(n==1){
     double bias=q*(u[i+1]-u[i])/3;
     double intercept=G*(1+bias);
     double half=.5*(intercept-.5*bias)-m.hinge[i]*inv;
     double full=intercept-bias-2*m.x[i]*inv;
     if(half>max(full,0.))return {i,-32};
     if(full<=0.)return {i,-1};
     h-=1;continue;
   }
   if(G<=n){int h=int(ceil(G)); if(h==1&&G>m.hinge[i]*inv)h=2; return {i,-h};}
   h-=n;
  }else if(h-candidate[i]+K(q*u[i+1])<=q*u[i+1]){
   double x=q*(u[i]+u[i+1])/2;
   double root=x+(h-candidate[i]+K(x)-x)/(1+(x<2?1./3:8/(3*x*x*x)));
   return {i,clamp(int(parts*(root/q-u[i])/(u[i+1]-u[i])+.5),0,parts)};
  }
 }
 return {a-1,parts};
 }
};
U cost=0,fallback=0,stopped=0;
uint64_t visits=0;
void exitrow(int l,int k,U key,const M&m){
 auto&b=bills[l][k];
 T s=T(m.p)*b.c+T(m.n)*b.n+T(m.d)*b.d;
 for(int i=r;i<a;i++)s+=T(m.p)*b.t[i]*ac(key,i)+T(m.x[i])*b.a[i];
 for(int i=0;i<H;i++)s+=T(m.p)*b.h[i]*hi(key,i);
 add(cost,bestexit(key,m,rnd(s),alt[l][k]));add(fallback,m.p);
}
void exitrow(U key,const M&m){add(cost,bestexit(key,m,beta(key,m),altend));add(fallback,m.p);}
ofstream evac("evac.log");
// If the accepted candidate is behind the true predecessor, switch to the reference
// rule at positive conditional gain. f=0 means expanded, f=1 means full cutoff.
U adjust(int f,int p,U priceU,U key,int l,int k){
 auto &bill=bills[l][k+1];
 T price=T(bill.c)+2*(T(bill.t[p])+bill.a[p]);
 for(int ii=p+1;ii<a;ii++)price+=T(ac(key,ii))*(T(bill.t[ii])+bill.a[ii]);
 for(int ii=0;ii<H;ii++)price+=T(hi(key,ii))*bill.h[ii];
 U gain=0,g0=bill.g0[f][p],g1=bill.g1[f][p];assert(g1>0);
 if(g0>=price){gain=g0-U(price)+g1/3;}
 else if(T(g0)+g1>price){
     U z=U(T(g0)+g1-price);
     U t=U(T(z)*Q/g1);
     U u=U(T(z)*t/Q);
     gain=U(T(u)*t/Q)/3;
 }
 return mul(priceU,Q-min(Q,gain));
}
using I=__int128_t;
// Use downward-rounded savings on the accepted empty segment.
U saving(U key,const M&m,int l,int k,int p,int t,U before){
 if(t>0 && ac(key,p)>0)return 0;
 int left=p;
 while(left>r&&ac(key,left-1)==0)--left;
 if(left==p&&t<=0)return 0;
 int c=max(t,0);
 U w=cuts[p][c].len-cuts[left][0].len;
 if(w<=1)return 0;--w;
 auto &b=bills[l][k+1];
 I amount=I(m.p)*(I(b.z[p][c])+I(before-1)*Q-b.c)+I(m.n)*(I(Q)-b.n)-I(m.d)*b.d;
 for(int i=r;i<a;i++)amount-=I(m.p)*ac(key,i)*b.t[i]+I(m.x[i])*b.a[i];
 int n=0;U ml=0,mh=0;
 for(int i=0;i<H;i++){
   U cnt=hi(key,i);n+=cnt;
   amount-=I(m.p)*cnt*b.h[i];
   ml+=cnt*dh[l][i][0];mh+=cnt*dh[l][i][1];
 }
 if(amount<0)amount-=m.p-1;
 I base=amount/I(m.p);
 I val=0;
 for(auto signal:hb[n]){
    if(!signal.prob)continue;
    I sh=I(signal.coef)-Q;
    I m1=base+((sh*I(sh>=0?ml:mh))>>S);
    if(m1+po[l][0].coef<=I(Q) && po[l][0].prob)continue;
    for(auto j:po[l]){
       if(!j.prob)continue;
       I m2=m1+I(j.coef)-Q;
       if(m2<=0)continue;
       U x=min(I(w),3*m2/4);
       U integrand=(I(x)*(m2-(2*x+2)/3))>>S;
       val+=(I(integrand)*((T(j.prob)*signal.prob)>>S))>>S;
    }
 }
 assert(val>=0&&val<UINT64_MAX);
 U original=(T(m.p)*((T(U(val))*golo[k])>>S))>>S;
 U best=original;
 for(auto &z:alt[l][k+1]){
   I saving=I(m.p)*(I(z.z[p][c])+I(before-1)*Q-z.c)+I(m.n)*(I(Q)-z.n)-I(m.d)*z.d;
   for(int i=r;i<a;i++) saving-=I(m.p)*ac(key,i)*z.t[i]+I(m.x[i])*z.a[i];
   for(int i=0;i<H;i++) saving-=I(m.p)*hi(key,i)*z.h[i];
   if(saving<=0)continue;
   I margin=saving/m.p;
   I x=min(I(w),8*margin/11);
   I amount=(x*(margin-(11*x+15)/16))>>S;
   assert(amount>=0&&amount<UINT64_MAX);
   U gain=(T(m.p)*((T(U(amount))*golo[k])>>S))>>S;
   best=max(best,gain);
 }
 add(sw,best-original);
 return best;
}
void block(Table&cur,Table&next,Table&end,int l,U cut){
 end.clear();
 for(int k=0;k<cap;k++){
  next.clear();Guide guide(l,k);visits+=cur.a.size();U both[MAX][2][31]={};
  U goW[MAX],goM[MAX],goH[4];
  for(int i=r;i<a;i++)goW[i]=mul(width[i],go[k]),goM[i]=mul(mid[i],go[k]);
  for(int i=0;i<H;i++)goH[i]=mul(highW[i],go[k]);
  for(auto &row:cur.a){
   auto&[key,m]=row;assert(m.p<=P+P/1000);
   if(m.p<cut){exitrow(l,k,key,m);continue;}
   end.put(key,scale(m,tail[k]));
   auto [p,t]=guide.decide(key,m);
   auto& y=cuts[p][max(0,t)];
   bool ext=t==-32;Rank&rank=ext?expanded[p]:ranks[p][ac(key,p)][max(0,-t)];
   U len=y.len,sec=y.sec;
   U before=1;
   T score=T(m.p)*y.len+T(m.n)*y.low+T(m.d)*y.base;
   for(int i=r;i<p;i++){
    U charge=ac(key,i)==1&&m.x[i]?adjust(1,i,width[i],key,l,k):width[i];
    score+=T(m.x[i])*charge+T(m.p)*y.coeff[i]*ac(key,i);before+=ac(key,i);
   }
   if(j<5&&t<0&&before==1&&ac(key,p)==1&&m.n<m.p){
     U coef=ext?4:2;
     if(m.x[p]<=(m.p-m.n)/coef){
       int eh=0;
       for(int ii=p+1;ii<a;ii++)eh+=extraC[l][ii]*ac(key,ii);
       for(int ii=0;ii<H;ii++)eh+=extraC[l][a+ii]*hi(key,ii);
       add(both[p][int(ext)][min(30,eh)],m.p-m.n-coef*m.x[p]);
     }
   }
   if(t<0){
    len+=rank.len;sec+=rank.sec;
    U extra=ext&&m.hinge[p]?adjust(0,p,rank.excess,key,l,k):rank.excess;
    score+=T(m.p)*(rank.len*before)+T(m.n)*rank.len;
    if(!ext&&t<=-2){
       int h=-t;
       U msq=min(m.p,m.hinge[p]);
       if(h==2)score+=T(msq)*extra;
       else{
          // Multiply the directed excess coefficient by ((h-1)P+D)/h.
          T amount=(T(h-1)*m.p+msq+h-1)/h;
          score+=amount*extra;
       }
    }else score+=T(ext?m.hinge[p]:m.p)*extra;
   }
   if(t==parts){
    U charge=ac(key,p)==1&&m.x[p]?adjust(1,p,width[p],key,l,k):width[p];
    score+=T(m.x[p])*charge;
   }
   else if(t>0)assert(ac(key,p)==0);
   add(cost,mul(rnd(score),go[k]));add(cost,mul(mul(sec,m.p),timeQ[k][l]));
   add(stageGain,saving(key,m,l,k,p,t,before));
   add(stopped,mul(m.p,mul(len,go[k])));
   for(int i=p;i<a;i++){
    U rate=i==p?mul(t<0?rank.rej:y.reject,go[k]):goW[i];
    if(!rate)continue;
    if(ac(key,i)>=31){add(cost,mul(m.n,rate));add(cost,mul(m.p,600*rate));add(fallback,mul(m.p,rate));continue;}
    M out=scale(m,rate);
    out.hinge[i]=0;
    if(!ac(key,i)){
       int k=i==p?t:0;assert(k>=0);
       out.hinge[i]=mul(out.p,propQ(max(0,parts-2*k),2*parts));
    }
    int n=ac(key,i);
    if(n){
       // D = first squared deficit coefficient after rejection.
       U D=n>=2 ? m.hinge[i]:min(m.p,m.x[i]+m.hinge[i]);
       assert(D<=m.p);
       if(!(i==p&&t<0))D=U((T(n)*D+m.p+n)/(n+1));
       out.hinge[i]=mul(D,rate);
    }
    if(i==p&&t<0){
     U old=mul(m.x[i],propQ(ext?1:n+2+t,n+2));
     U v1=mul(old,goW[i])+mul(m.p,mul(rank.mom,go[k]));
     U v2=mul(m.p,mul(rank.virtualmom,go[k]));
     out.x[i]=ext?v1:min(v1,v2);
    }else add(out.x[i],mul(m.p,i==p?mul(y.mom,go[k]):goM[i]));
    next.put(key+mark(i),out);
   }
   for(int i=0;i<H;i++){
    if(hi(key,i)>=63){add(cost,mul(m.n,goH[i]));add(cost,mul(m.p,600*goH[i]));add(fallback,mul(m.p,goH[i]));continue;}
    next.put(key+hmark(i),scale(m,goH[i]));
   }
  }
  if(j<5)for(int i=r;i<a;i++)for(int z=0;z<2;z++)for(int c=0;c<=30;c++)if(both[i][z][c])
   evac<<j<<" "<<l<<" "<<k<<" "<<i<<" "<<z<<" "<<c<<" "<<both[i][z][c]<<" "<<goW[i]<<" "<<setprecision(17)<<u[i]<<" "<<u[i+1]<<" "<<L<<" "<<W<<" "<<B<<'\n';
  swap(next,cur);
 }
 for(auto &row:cur.a)exitrow(l,cap,row.key,row.m);
 swap(cur,end);
}
void shift(Table&cur,Table&next,Table&end,U cut){
 U change=read(),factor=read(),cu[MAX],cw[MAX]; 
 // number of low slots follows from current and subsequent calendar
 int r2=read();
 assert(r2>=r&&r2<a&&r2<=r+1);for(int i=r;i<=r2;i++)cu[i]=read(),cw[i]=read();
 int done=read(),append=read(),H2=read();assert((int)read()==r2);int a2=read();
 assert(a2>r2&&a2<=a&&a-a2<=1);
 U splits[64][64];for(int n=0;n<=63;n++)for(int m=0;m<=n;m++)splits[n][m]=read();
 U pois[63],tailProb,tailMoment;
 if(append){for(U&x:pois)x=read();tailProb=read();tailMoment=read();}
 double nextL=dd(),RR=dd();
 next.clear();
 for(auto&[key,m]:cur.a){assert(m.p<=P+P/1000);
   if(m.p<cut){exitrow(key,m);continue;}
   M y{};y.p=m.p;y.n=m.n;y.d=rnd(T(m.n)*change+T(m.d)*factor);
   for(int i=r;i<=r2;i++){
     add(y.n,ac(key,i)*m.p);
     add(y.d,rnd(T(m.p)*cu[i]*ac(key,i)+T(m.x[i])*cw[i]));
   }
   int tag=clamp(int((double(y.n)-y.d)/y.p*(labels*nextL/3)+.5),0,31);
   U q=U(tag)<<59;
   for(int i=r2+1;i<a;i++){
      q+=ac(key,i)*mark(i-1);y.x[i-1]=m.x[i];y.hinge[i-1]=m.hinge[i];
   }
   for(int i=1;i<H;i++)q+=hi(key,i)*hmark(i-done);
   int n=hi(key,0);
   for(int b=0;b<=n;b++)if(splits[n][b]){
     if(b>31){add(cost,mul(m.n,splits[n][b]));add(cost,mul(m.p,600*splits[n][b]));add(fallback,mul(m.p,splits[n][b]));continue;}
     M z=scale(y,splits[n][b]);
     assert(z.p<=P+P/1000);U id=q;
     if(b){assert(a2==a);id+=b*mark(a2-1);z.x[a2-1]=(z.p*b+1)/2; z.hinge[a2-1]=b==1?mul(z.p,Q/2):z.p;}
     if(!done)id+=hmark(0)*(n-b);else assert(b==n);
     next.put(id,z);
   }
 }
 swap(cur,next);
 if(append){
   next.clear();
   // A newly exposed count may be large. Use a uniform bound at the stage boundary.
   for(auto&[key,m]:cur.a){assert(m.p<=P+P/1000);
     U ub=m.n;
     add(cost,mul(ub,tailProb));add(cost,mul(m.p,tailMoment+600*tailProb));add(fallback,mul(m.p,tailProb));
     for(int n=0;n<=62;n++)next.put(key+n*hmark(H2-1),scale(m,pois[n]));
   }
   swap(cur,next);
 }
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);
 fit::load(argv[6],atof(argv[7]));kernel::load(argv[8],atof(argv[9]));ifstream guide(argv[5]);assert(guide);
 double vv;
 while(guide>>vv){
   auto&row=predictions[vv];
   for(auto &val:row){guide>>val;assert(guide);}
 }
 assert(predictions.size()>1);
 
 A=read();H0=read();J=read();parts=read();cap=read();assert(A<=MAX&&H0<=4&&parts<=32&&cap<=8);
 R=atof(argv[1]);double c0=atof(argv[2]);disc=atof(argv[3]);labels=atof(argv[4]);v=1;
 for(auto& n:hb)for(auto& v:n)v={read(),read()};
 Table cur,end,next;cur.put(0,M{P});
 for(j=0;j<J;j++){
  readstage();assert(v<52&&W>2);make_ranks();U cut=U(c0*P*pow(v,-0.6))+1;
  for(int l=0;l<B;l++)block(cur,next,end,l,cut);
  add(totalGain,stageGain);assert(cost>=stageGain);cost-=stageGain;stageGain=0;
  U alive=0,price=0;
  for(auto&[key,m]:cur.a){assert(m.p<=P+P/1000);add(alive,m.p);auto z=beta(key,m);add(price,j==J-1?bestexit(key,m,z,altend):z);}
  assert(stopped+fallback+alive>=P);
  cout<<j<<" "<<cur.a.size()<<" "<<visits<<" "<<setprecision(12)<<double(alive)/P<<" "<<double(fallback)/P<<" "<<double(cost+price)/P<<" "<<double(stopped+fallback+alive)/P<<" "<<clock()*1./CLOCKS_PER_SEC<<" "<<totalGain<<" "<<sw<<" "<<exits<<endl;
  if(j==J-1){add(cost,price);evac<<"total "<<stopped+fallback+alive-P<<" "<<cost<<endl;break;}
  shift(cur,next,end,cut);v*=R;
 }
 cout<<cost<<" / "<<P<<" = "<<setprecision(14)<<double(cost)/P<<"  rows "<<visits<<endl;
}
