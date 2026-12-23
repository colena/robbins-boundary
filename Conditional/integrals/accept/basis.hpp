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
#include "fast.hpp"
V dist(const V &rates,I mass,int n){return fast_dist(rates,mass,n);}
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
