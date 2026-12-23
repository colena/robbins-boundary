#include<bits/stdc++.h>
#include<cfenv>
using namespace std;
using I=long long;using J=__int128;using R=long double;
const I U=1000000000000LL;
const I one=U;
using V=vector<I>;
I dn(I a,I b){assert(a>=0&&b>=0);return J(a)*b/U;}
I up(I a,I b){assert(a>=0&&b>=0);return (J(a)*b+U-1)/U;}
I divd(I a,I b){assert(a>=0&&b>0);return J(a)*U/b;}
I divu(I a,I b){assert(a>=0&&b>0);return (J(a)*U+b-1)/b;}
I root(I x){assert(x>=0);I y=U*sqrtl(R(x)/U);while(J(y)*y>J(x)*U)--y;while(J(y+1)*(y+1)<=J(x)*U)++y;return y;}
I pos(I x){return max(x,0LL);}
I logd(I x,I y){assert(x>=y&&y>0);I s=0;while(x>=2*y){s+=693147180559LL;y*=2;}I z=divd(x-y,x+y),q=dn(z,z);for(int k=1;z;k+=2){s+=2*z/k;z=dn(z,q);}return s;}
I expu(I x){ // exp(-x)
 if(x<=0)return U;
 if(x>30*U)return 10;
 // (1+x/2^16)^(-2^16)
 I a=divu(U,U+x/65536);for(int j=0;j<16;j++)a=up(a,a);return a;
}
I expd(I x){
 if(x>30*U)return 0;
 assert(x>=0);I a=U-(x+65535)/65536;for(int j=0;j<16;j++)a=dn(a,a);return a;
}
// Lower dyadic arithmetic for the Poisson convolution.
using UInt=uint64_t;
using DB=__uint128_t;
int digits(DB q){UInt h=UInt(q>>64);return h?128-__builtin_clzll(h):q?64-__builtin_clzll(UInt(q)):0;}
struct Ball{
 UInt m=0;
 int e=-1000000;
};
Ball normal(DB m,int e){
 if(!m)return {};
 int shift=digits(m)-63;
 return {UInt(shift>=0?m>>shift:m<<(-shift)),e+shift};
}
V dist(const V &rates, I mass,int n){
 assert(0<=mass&&mass<5000*U&&0<n&&n<=50000);
 assert(rates.size()<=601);
 Ball z=normal((DB(1)<<63)-(DB(mass)*(1LL<<27)+U-1)/U,-63);
 for(int i=0;i<36;++i)z=normal(DB(z.m)*z.m,z.e*2);
 vector<pair<int,UInt>> w;I tot=0;
 for(int i=1;i<(int)rates.size();++i)if(rates[i]){assert(0<rates[i]&&rates[i]<=mass);tot+=rates[i];w.push_back({i,UInt(rates[i])*i});}
 assert(tot<=mass);
 vector<Ball>a(n+1);V v(n+1);a[0]=z;I vv=0;
 for(int j=0;j<=n;++j){
  if(j){
   int e=-1000000;
   for(auto t:w){if(t.first>j)break;e=max(e,a[j-t.first].e);}
   DB q=0;
   for(auto t:w){if(t.first>j)break;auto k=a[j-t.first];int sh=e-k.e;if(sh<63)q+=DB(k.m>>sh)*t.second;}
   if(q){
    int s=127-digits(q);assert(s>=0);
    a[j]=normal((q<<s)/(UInt(U)*j),e-s);
   }
  }
  assert(a[j].e<=0);
  if(a[j].e>-128)v[j]=I((DB(a[j].m)*U)>>(-a[j].e));
  vv+=v[j];
 }
 assert(vv<=U);return v;
}
struct Band{I l,h,B;};
vector<Band> bands;
struct Point{
 I x,t; int j;
};
I mul32(int x){return x*U/32;}
I Kd(I x){if(x<=2*U)return U-(x+2)/3;return divd(4*U,3*up(x,x));}
I Ku(I x){if(x<=2*U)return U-x/3;return divu(4*U,3*dn(x,x));}
struct Rate{
 V v;
 I mass=0,mean=0;
 Rate(int m):v(m+1){}
 void add(int j,I lower,I upper,I jumpL,I jumpH){ // [j/m,j+1/m]
  int m=int(v.size())-1;
  if(!upper)return;
  assert(j>=0&&j<m&&upper>=lower);
  if(j>0)v[j]+=pos((j+1)*lower-m*jumpH);
  v[j+1]+=pos(m*jumpL-j*upper);
  mass+=(j?upper:m*jumpH);mean+=jumpH;
 }
 void high(int j,int m,I p,I q,I lam,bool neg){ // K(p) between j/m,(j+1)/m. p,q are approximations
  if(q<=p||!lam)return;
  I trap=0,top=0;
  if(p>=2*U){trap=4*divd(U,p)/3-(4*divu(U,q)+2)/3;top=(4*divu(U,p)+2)/3-4*divd(U,q)/3;}
  else {assert(q<=2*U);trap=dn(q-p,U-(p+q+5)/6);top=up(q-p,U-(p+q)/6);}
  I w=dn(q-p,lam),z=up(q-p,lam);
  I dl=dn(pos(trap),lam),du=up(top,lam);
  if(!neg)add(j,w,z,dl,du);else add(m-1-j,w,z,pos(w-du),pos(z-dl));
 }
};
struct Bin{
 I a,b,begin,end,B;
};
struct Low{
 I q1=0,q2=0,p1=0,p2=0;
 void include(I a,I b,const Band &z,I v){
  if(v<=z.l)return;
  I left=z.l,right=min(z.h,v);
  // intensity v/left - max(v/right, B/p) positive
  I l=divd(v,left),h=divu(v,left),r=divd(v,right),s=divu(v,right);
  I m=divd(dn(z.B,left),v),n=divd(dn(z.B,right),v);
  I aa=max(a,m),bb=min(b,n);
  // below switch at m small negative error in untruncated expression
  I err=24*(1+v/U);
  if(bb>aa){
    I ld=logd(bb,aa),lu=ld+200;
    I dx=bb-aa,dx1=dn(dx,(aa+bb)/2),dx2=up(dx,(aa+bb+1)/2);
    q1+=pos(dn(dx,l)-up(z.B,lu)-err);q2+=pos(up(dx,h)-dn(z.B,ld)+err);
    p1+=pos(dn(dx1,l)-up(z.B,dx)-err);p2+=pos(up(dx2,h)-dn(z.B,dx)+err);
  }
  if(b>max(a,n)){
    I x=max(a,n),d=b-x;
    q1+=pos(dn(d,pos(l-s))-err);q2+=up(d,h-r)+err;
    p1+=pos(dn(dn(d,(x+b)/2),pos(l-s))-err);p2+=up(up(d,(x+b+1)/2),h-r)+err;
  }
 }
};
Low lowint(I v,I a,I b){Low L;for(auto z:bands)L.include(a,b,z,v);return L;}
Rate low(I v,I x,int m,int factor){
 // toll p/factor
 Rate r(m);assert(m%factor==0);
 I gap=U/(m/factor);assert(gap*(m/factor)==U);
 for(int j=0;j*gap<x;j++){
  Low t=lowint(v,j*gap,min(x,(j+1)*gap));r.add(j,t.q1,t.q2,t.p1/factor,(t.p2+factor-1)/factor);
 }
 return r;
}
void highpair(Rate &n,Rate&p,I x,I B,I h,int m){
 I lam=h-U;
 // Note p and n masses exclude zero jumps
 auto cut=[m](int j){if(j>=m/3)return (3LL*(m-j)*U)/m;
   I a=root(4*U*m/(3*j));while(J(a+1)*(a+1)*3*j<=J(U)*U*4*m)++a;return a;};
 for(int j=1;j<m;j++){
   I a=cut(j+1),b=cut(j);
   I c=max(B,a);
   if(c+1<b){n.high(j,m,c+1,min(x,b),lam,true);p.high(j,m,max(c+1,x),b,lam,false);}
   {n.mass+=up(4,lam);p.mass+=up(4,lam);}
 }
 I t=cut(1);
 assert(t>=x);
 I q=dn(lam,4*divd(U,t+1)/3),w=up(lam,(4*divu(U,t)+2)/3);
 p.v[1]+=m*q;p.mass+=m*w;
}
I minsum(const V&p,const V&n,I a,I b,int m){
 // E min(P+a,N+b)
 I mass=0,mom=0;for(int i=0;i<(int)n.size();++i)mass+=n[i];
 I result=0;int j=0;
 for(int i=0;i<(int)p.size();++i)if(p[i]){
  I d=a+i*U/m;
  while(j<(int)n.size()&&b+j*U/m<=d){mass-=n[j];mom+=dn(n[j],b+j*U/m);++j;}
  result+=dn(p[i],mom+dn(mass,d));
 }
 return result;
}
I lateptimpl(I l,I h,I B,I x,int m,bool neg){
  Rate n=low(h,B,m,3),p(m);
  highpair(n,p,x,B,h,m);
  int N=(m*(8+3*(h/U+1)));
  auto pp=dist(p.v,p.mass,N),nn=dist(n.v,n.mass,N);
  I EP=up(h-U,x>=2*U?(4*divu(U,x)+2)/3:2*U-x+(up(x,x)+5)/6);
  I EN=(lowint(h,0,B).p2+2)/3+up(h-U,x<=2*U?(up(x,x)-dn(B,B)+5)/6:x-2*U+(4*divu(U,x)+2)/3-(dn(B,B)/6));
  // EN for x>2: ∫_B^x (1-K)= x-2+4/(3x)-B²/6
  I a0=4*U/3+Kd(x)-x;
  I a=a0+3;
  I shift=0;
  if(neg){
   // correction mean h-l * (2-x + (B^2/6−meanCorrectionL)/h)
   I corr=0;
   for(auto z:bands)if(l>z.l)corr+=dn(dn(z.B,z.B),min(z.h,l)-z.l)/6;
   I d=up(h-l,2*U-x+divu(pos((up(B,B)+5)/6-divd(corr,l)),h));
   a=a0;shift=up(h-l,2*U-x+divu(pos((up(B,B)+5)/6-divd(corr,l)),l));(void)d;
  }else shift=up(h-l,x-2*U);
  auto cost=[&](I a)->I{I q=0;
  if(neg)q=EN+pos(-a)-minsum(nn,pp,pos(-a),pos(a),m);
  else q=EP+pos(a)-minsum(pp,nn,pos(a),pos(-a),m);
  assert(q>=0);
  return q;};
  I q0=cost(a),q1=cost(a+(neg?-shift:shift));
  I d=divu(h,l),gamma=min(U,U/2+(up(up(d,d),d)-U+7)/8);
  return q0+up(pos(q1-q0),gamma);
}
I latept(I l,I h,I B,I x,int m,bool neg){
  static map<tuple<I,I,I,int,bool>,I> seen;
  if(l!=h)return lateptimpl(l,h,B,x,m,neg);
  auto key=make_tuple(l,B,x,m,neg);
  auto it=seen.find(key);
  if(it==seen.end())it=seen.emplace(key,lateptimpl(l,h,B,x,m,neg)).first;
  return it->second;
}
// Improved positive part comparison. Fix z and elapsed time T and accept only below z until T, then use reference.
struct Step{
 I z,T,r,s,cL,cH,costU,meanL;
 Step(I z,I T):z(z),T(T),r(U-T),s(expu(dn(z,T))){
  assert(z>0&&up(r,z)<=2*U);
  cL=divd(U-s,z)+dn(s,r)/3;
  cH=divu(U-s,z)+(up(s,r)+2)/3;
  I p=dn(r,z),q=up(r,z);
  I L=2*U-p+(up(q,q)+5)/6;
  I coef=(7*U+2)/3-(U+p)/2+up(divu(T,r),L);
  costU=(U+z+1)/2+up(s,coef);
  meanL=divd(2*s,r)+dn(U-s,z)/2;
 }
 I Lag(I x){ // ceil expected tail integral
   I p=dn(r,x),q=up(r,x);
   return up(divu(s,r),2*U-p+(up(q,q)+5)/6)+up(U-s,divu(up(z-x,z-x),2*z));
 }
 // approximate psi with absolute error <= 128e-12 except q below first positive cutoff. Handle q=0 separately
 I Psi(I x,int j,int m){
   if(!j)return Lag(x);
   I q=j*U/m;assert(q>0&&q<=U&&m<=600&&r>=U/2&&cL>=U/4&&s>=U/3);

   // exact comparisons in terms of qdown and s(1-rz/3)
   if(J(q)*3*U*U >= J(s)*(J(3)*U*U-J(r)*z)){
    I a=pos(U-dn(cL,x)-q);
    return divu(up(a,a),2*cL);
   }
   I lag;
   if(3*q<s)lag=divd(2*root(4*dn(q,s)/3),r);
   else lag=divd(2*s-divu(3*up(s-q,s-q),2*s),r);
   return pos(Lag(x)+up(x,q)-lag);
 }
};
I mins2(const V&p,const V&n,I a,I b,int m,int M,I c){
 I mass=0,mom=0;for(I j:n)mass+=j;
 I result=0;int j=0;
 for(int i=0;i<(int)p.size();++i)if(p[i]){
   I d=a+i*U/m;
   while(j<(int)n.size()&&b+j*c/M<=d){mass-=n[j];mom+=dn(n[j],b+j*c/M);++j;}
   result+=dn(p[i],mom+dn(mass,d));
 }
 return result;
}
I steppt(I l,I h,I B,I x,Step &g,int m,bool neg){
  int M=m/3;
  auto n=low(h,B,M*2,2);
  // add homogeneous jumps (B,x] with weights p/Mstep. If x>2 more entries needed.
  n.v.resize(3*M+1);
  assert(x<=3*U);
  for(int j=0;j<3*M;j++){
    I p=max(B,j*U/M),q=min(x,(j+1)*U/M);
    if(q<=p)continue;
    I mass=dn(h-U,q-p),hi=up(h-U,q-p);
    I mean=dn(mass,(p+q)/2),top=up(hi,(p+q+1)/2);
    n.v[j]+=pos((j+1)*mass-M*top);n.v[j+1]+=pos(M*mean-j*hi);n.mass+=hi;
  }
  V psi(m+2),rates(m+1);
  for(int j=0;j<=m;j++)psi[j]=g.Psi(x,j,m);
  const I eps=600;
  for(int j=1;j<=m;j++)rates[j]=dn(h-U,m*pos(psi[j-1]+psi[j+1]-2*psi[j]-4*eps));
  I pbound=up(h-U,m*(psi[0]-psi[1]+2*eps));
  int N=8+int(4*(h/U+1));
  V nn=dist(n.v,n.mass,N*M),pp=dist(rates,pbound,N*m);
  I a=g.costU-dn(g.cL,x)-x;
  I ep=up(h-U,g.Lag(x));
  auto at=[&](I t)->I{
    I f=a+t;
    return ep+pos(f)-mins2(pp,nn,pos(f),pos(-f),m,M,g.cL);
  };
  I v0=at(0);
  // Upper drift of step margin for earlier times
  I delta=up(h-l,pos(x-g.meanL));
  I v1=at(delta);
  if(neg){
    I a0=4*U/3+Kd(x)-x;
    auto ma=[&](I v){
      I corr=0;
      for(auto z:bands)if(v>z.l)corr+=dn(dn(z.B,z.B),min(z.h,v)-z.l)/6;
      return a0+dn(v-U,2*U-x)+divd(corr,v);
    };
    v0-=ma(h);v1-=ma(l);
  }
  // weights positive; use v0, v1 upper and adjacent envelope in time
  I d=divu(h,l),gamma=min(U,U/2+(up(up(d,d),d)-U+7)/8);
  return v0+up(pos(v1-v0),gamma);
}

I regular(I l,I h,I B,int m,int F){
 I total=0;
 assert(U%F==0);
 for(int k=0;k<2;k++){
  bool neg=!k;I x=k?2*U:B,end=k?4*U:2*U;
  I y=latept(l,h,B,x,m,neg);
  while(x<end){
    I z=min(end,x+U/F),w=latept(l,h,B,z,m,neg);
    I aw=y+w;
    if(h<=8*U&&z<=5*U/2){
      I T=h<=5*U/4?U/4:h<=3*U/2?U/5:h<=2*U?3*U/20:h<=3*U?U/20:U/40;
      T=max(T, U-divd(2*U,z));
      Step g(z,T);
      aw=min(aw,steppt(l,h,B,x,g,m,neg)+steppt(l,h,B,z,g,m,neg));
    }
    total+=aw<0?-dn(z-x,-aw)/2:(up(z-x,aw)+1)/2;
    y=w;x=z;
  }
 }
 return total;
}
I late(I l,I h,I B,int m,int F){
 if(h>4*U)return regular(l,h,B,m,F);
 // Common time weight throughout. Affine time intensity interpolation.
 I rho=divu(h,l);
 I wt=up(up(rho,rho),rho);
 I excess=(wt-U+7)/8;
 I den=dn(l,l);
 I cc=0;for(auto band:bands)if(h>band.l)
   cc+=divu(band.B,2*den);
 auto chord=[&](I low,I high,I mixed){
  I a=low+high; I val=(a+int(a>0))/2;
  val+=up(excess,pos(low-high));
  return val+(up(up(h-l,h-l),cc+mixed)+5)/6;
 };
 I total=0;
 for(int k=0;k<2;k++){
  bool neg=!k;I x=k?2*U:B,end=k?4*U:2*U;
  I y=chord(latept(l,l,B,x,m,neg),latept(h,h,B,x,m,neg),2*U);
  while(x<end){
    I z=min(end,x+U/F);
    I w=chord(latept(l,l,B,z,m,neg),latept(h,h,B,z,m,neg),2*U);
    I aw=y+w;
    if(z<=5*U/2){
      I T=h<=5*U/4?U/4:h<=3*U/2?U/5:h<=2*U?3*U/20:h<=3*U?U/20:U/40;
      T=max(T, U-divd(2*U,z));
      Step g(z,T);
      I u=chord(steppt(l,l,B,x,g,m,neg),steppt(h,h,B,x,g,m,neg),up(x,g.Lag(x)));
      I v=chord(steppt(l,l,B,z,g,m,neg),steppt(h,h,B,z,g,m,neg),up(z,g.Lag(z)));
      aw=min(aw,u+v);
    }
    total+=aw<0?-dn(z-x,-aw)/2:(up(z-x,aw)+1)/2;
    y=w;x=z;
  }
 }
 return total;
}
V kval(381);I C;
I positivepart(I r,I W,I B,I lam,I &prob,I &a,I &j,I &var,I &mom){
 // E [r - 6λ/(z+X)]_+
 if(!r||!lam)return r;
 if(r<U/1000)return r;
 a=divd(6*lam,r);
 I h=max(U/20,root(2*dn(lam,W)));
 I z=up(lam,B+divu(2*W,h));
 I d=divu(h,h+17*U/2);
 I zm=up(d,h),varZ=(up(up(d,d),zm)+2)/3;
 for(int i=1;i<=8;i++){
   I t=divu(h,h+i*U);t=up(t,t);zm+=t;varZ+=up(t,t);
 }
 I q=z+zm+U-a;
 if(q< -1000*U)return up(r,divu(varZ+U,4000*U));
 assert(q<2500*U);
 I t=(q+root(up(abs(q),abs(q))+varZ+U)+2)/2;
 j=q-U;var=varZ;
 if(j<0){
  t=min(t,expu(-j)+(varZ+1)/2);
  I w1=divu(h,h+U);w1=up(w1,w1);
  if(w1<U&&j+divu(varZ,2*(U-w1))<0)t=min(t,expu(-j-divu(varZ,2*(U-w1))));
 }
 mom=t;for(int k:{1,2,3,4,5}){
   I theta=k*U/8;
   I val=dn(theta,pos(-q))-up(up(theta,theta),divu(varZ+U,2*(U-theta)));
   if(val>0)t=min(t,divu(expu(val),theta));
 }
 prob=min(t,U);return up(r,divu(max(t,U),a+max(t,U)));
}
I staticcost(I T,I x,I u,I d,I B,I lam,int extra,I theta,I offset){
 d-=dn(theta,offset); I left=up(U-theta,x);assert(up(x,pos(d))<=left);
 I P=T+up(x,pos(d)), M=pos(P-dn(u,pos(-d)));
 if(!M)return 0;
 I W=T+left+B*extra,r=U;
 r-=divd(logd(T+left,P),x);
 r-=divd(logd(P,M),u);
 r-=divd(logd(W,T+left),B);
 if(r<=0)return 0;
 I prob=U,a=0,j=0,var=0,mom=0; I z=positivepart(r,W,B,lam,prob,a,j,var,mom);
 I cross=0;
 if(d>0&&T)cross=divd(logd(T+dn(x,d),T),x);
 auto f=[&](I z)->I{
 I slope=T?u:x;
 I answer=up(divu(M,slope),U-expd(up(slope,z)));
 if(d>0&&T){

  if(cross>z)answer=min(answer,up(divu(M,x),U-expd(up(x,z))));
  else answer=min(answer,d+up(divu(T,u),U-expd(up(u,z-cross))));
 }
 return answer;
 };
 I best=min(P,up(prob,f(z)));
 if(best<=500000||!mom||j>2*U)return best;
 auto g=[&](I s)->I{
  I ans=0;
  const I w[]={393469340289,238651218543,232544157936,85548214870,43049121370,6737947001};
  const I v[]={229252958733,729252958733,1418023293132,2418023293132,3686964714502,6000000000001};
  for(int k=0;k<6;++k){I t=s+v[k];ans+=up(w[k],f(up(r,divu(t,a+t))));}return ans;
 };
 if(j<0)return min(best,up(mom,g(0)));
 return min(best,g(j)+up((var+1)/2,g(0)));
}
I singcost(I x,I d,I lam,I B,int extra){
 if(d<=0)return 0;
 I k=kval[(x*200+U-1)/U];
 if(!k)k=expd(x);
 I a=d-k-extra*expd(B);if(a<=0)return 0;
 // Lower endpoints of the transformed exponential cloud, for each B,lambda.
 const int m=600;
 static map<pair<I,I>,V> cache;
 auto key=make_pair(B,lam);
 auto find0=cache.find(key);
 if(find0==cache.end()){
   V w(m+1);I mass=0;
   auto cut=[=](int j){return pair<I,I>{j,m};};
   for(int j=1;j<m;++j){
    auto [p,q]=cut(j);auto [p1,q1]=cut(j+1);
    if(J(p1)*U>J(expd(B))*q1) break;
    I z=logd(p1*q,p*q1);
    w[j]=dn(lam,z);mass+=w[j]; 
   }
   find0=cache.emplace(key,dist(w,mass,min(48000,500+int(150*(lam/U+1))))).first;
 }
 const V&pp=find0->second;
 for(int j=0;j<(int)pp.size();++j)a-=dn(pp[j],min(d-k-extra*expd(B),j*U/m));

 return a;
}
I earlypt(I l,I h,I x,I B,int m){
 I lam=l-U,u=min(x,divd(bands[0].B,h));
 I d=U+x-C,s=up(x,pos(d));
 auto t=low(h,x,m*2,2);I capT=2*t.mean+s;
 auto pp=dist(t.v,t.mass,(8+4*(h/U+1))*m);
 I err=0;
 const int G=3; vector<V> single(G+1);for(int k=0;k<=G;k++)single[k].resize(k*(t.v.size()-1)+1);
 auto ones=[&](const Rate&r,int mult){
    if(u<U/m)return;
    V prev(1,expd(r.mass));
    for(int k=1;k<=G;k++){
      if(k>1&&h>8*U) break;
      V pm(single[k].size());
      for(int j=1;j<(int)r.v.size();++j)if(r.v[j])
       for(int i=0;i<(int)prev.size();i++)if(prev[i])
         pm[i+j]+=dn(prev[i],r.v[j])/k;
      for(int j=1;j<(int)pm.size();++j)single[k][j]+=pm[j]/mult;
      swap(prev,pm);
    }
 };
 ones(t,h<=4*U?2:1);
 if(h<=4*U){
   auto v=low(l,x,m*2,2);auto qq=dist(v.v,v.mass,(8+4*(h/U+1))*m);
   for(int j=0;j<(int)pp.size();++j)pp[j]=(pp[j]+qq[j])/2;
   ones(v,2);
   capT=v.mean+t.mean+s;
   I coeff=up(x,x);for(auto band:bands)if(l>=band.h)coeff+=divu(band.B,dn(l,l));
   err=(up(up(h-l,h-l),coeff)+11)/12;
 }
 const I thetas[]={0,U/4,U/2,3*U/4,19*U/20}; I result[5]; fill(begin(result),end(result),capT); I offset=kval[(x*200+U-1)/U];
 Low high=lowint(l,x,B);
 I prob=U-expu(high.q1);

 for(int j=0;j<(int)pp.size();++j)if(pp[j]){
   I T=j*U/m;
   for(int q=0;q<5;++q){
   I theta=thetas[q];
   if(q&&(h>2*U||x<13*U/10||!offset||d-dn(theta,offset)>U-theta-1))continue;
   I sub=T+s,credit[G+1]={};
   for(int k=0;k<2;k++)if(k?prob:prob<U){
    I f=staticcost(T,x,u,d,B,lam,k,theta,offset);
    if(!j&&d>0&&u>=U/m)f=min(f,singcost(x,d,lam,B,k));
    I wt=k?prob:U-prob;
    for(int n=1;n<=G;n++)if(f>0&&j<(int)single[n].size()&&single[n][j]&&T/n-U/m>u){
       I f1=staticcost(T,x,min(x,T/n-U/m),d,B,lam,k,theta,offset);
       credit[n]+=dn(wt,pos(f-f1));
    }
    sub-=up(wt,f);
   }
   assert(sub>=-500000);
   result[q]-=dn(pp[j],pos(sub));
   for(int n=1;n<=G;n++)if(credit[n])result[q]-=dn(single[n][j],pos(credit[n]+min(0LL,sub)));
   }
 }
 assert(*min_element(result,result+5)>=0);
 return err+(*min_element(result,result+5));
}
I early(I l,I h,I B,int m,int F){
 I answer=0,x=0,last=0;
 while(x<B){I y=min(B,x+U/F),g=earlypt(l,h,y,B,m);
 I correction=(up(up(y-x,y-x),h+U)+11)/12;
 answer+=up(y-x,min(g,(g+last+1)/2+correction));x=y;last=g;}
 return answer;
}
int main(int argc,char**argv){
 
 
 int typ=atoi(argv[1]);C=atoll(argv[2])*1000000LL;
 if(argc>3){ifstream in(argv[3]);assert(in.good());for(int i=0;i<=380;i++){in>>kval[i];kval[i]*=1000000;}}
 int n;cin>>n;for(int i=0;i<n;i++){I l,h,b;cin>>l>>h>>b;bands.push_back({l,h,b});}
 I l,h,b;int m,F;
 while(cin>>l>>h>>b>>m>>F){
  cout<<(typ?late(l,h,b,m,F):early(l,h,b,m,F))<<'\n';
 }
 return 0;
}
