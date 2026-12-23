// Scalar old-charge and reference-price comparisons with one initial mark.
// Build with check_singletons.py, on x86-64 Linux using GCC.
#ifdef NDEBUG
#error Enable assertions.
#endif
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
vector<Band> bands; I old;const I V0=5*U/4;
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
  if(z.l==U){
    // First band accepts below old/v. Its contribution is homogeneous above old/v.
    I m=divd(old,v);
    I l=pos(v-divu(v,right)),h=pos(v-divd(v,right));
    I d1=pos(b-max(a,m+1)),d2=pos(b-max(a,m));
    q1+=dn(l,d1);q2+=up(h,d2);
    p1+=dn(l,dn(d1,(b+max(a,m+1))/2));
    p2+=up(h,up(d2,(b+max(a,m)+1)/2));
    return;
  }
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
I latept(I l,I h,I B,I x,int m,bool neg){
  Rate n=low(h,B,m,3),p(m);
  highpair(n,p,x,B,h,m);
  int N=(m*(8+3*(h/U+1)));
  auto pp=dist(p.v,p.mass,N),nn=dist(n.v,n.mass,N);
  I EP=up(h-U,x>=2*U?(4*divu(U,x)+2)/3:2*U-x+(up(x,x)+5)/6);
  I EN=(lowint(h,0,B).p2+2)/3+up(h-U,x<=2*U?(up(x,x)-dn(B,B)+5)/6:x-2*U+(4*divu(U,x)+2)/3-(dn(B,B)/6));
  // EN for x>2: ∫_B^x (1-K)= x-2+4/(3x)-B²/6
  I a0=4*U/3+Kd(x)-x;
  I a=a0+3;
  if(neg){
   // Missing mean from other marks can increase by at most (h-l)*B^2/(6h).
   // Within the initial holding period the lower bound in v is p^2/(6v)*(v-1).
   I drift=l<V0?divu((up(old,old)+5)/6,dn(l,h)):divu((up(B,B)+5)/6,h);
   I d=up(h-l,2*U-x+drift);
   a=a0-d-(divu(old,l)+2)/3;
  }else a+=up(h-l,x-2*U)-divd(old,h)/3;
  I q=0;
  if(neg)q=EN+pos(-a)-minsum(nn,pp,pos(-a),pos(a),m);
  else q=EP+pos(a)-minsum(pp,nn,pos(a),pos(-a),m);
  assert(q>=0);
  return q;
}
I late(I l,I h,I B,int m,int F){
 I total=0;
 assert(U%F==0);
 for(int k=0;k<2;k++){
  bool neg=!k;I x=k?2*U:B,end=k?4*U:2*U;
  I y=latept(l,h,B,x,m,neg);
  if(l<V0&&neg)total+=up(divu(old,l)-divd(old,h),y);
  while(x<end){
    I z=min(end,x+U/F),w=latept(l,h,B,z,m,neg);
    total+=(up(z-x,y+w)+1)/2;
    y=w;x=z;
  }
 }
 return total;
}
I C;
I positivepart(I r,I W,I B,I lam,I &prob){
 // E [r - 6λ/(z+X)]_+
 if(!r||!lam)return r;
 if(r<U/1000)return r;
 I a=divd(6*lam,r);
 I h=max(U/20,root(2*dn(lam,W)));
 I z=up(lam,B+divu(2*W,h));
 I d=divu(h,h+U/2);
 I zm=up(d,h),varZ=(up(up(d,d),zm)+2)/3;
 I q=z+zm+U-a;
 if(q< -1000*U)return up(r,divu(varZ+U,4000*U));
 assert(q<2500*U);
 I t=(q+root(up(abs(q),abs(q))+varZ+U)+2)/2;
 I j=q-U;
 if(j<0){
  t=min(t,expu(-j)+(varZ+1)/2);
  I w1=divu(h,h+U);w1=up(w1,w1);
  if(w1<U&&j+divu(varZ,2*(U-w1))<0)t=min(t,expu(-j-divu(varZ,2*(U-w1))));
 }
 for(int k:{1,2,3,4,5}){
   I theta=k*U/8;
   I val=dn(theta,pos(-q))-up(up(theta,theta),divu(varZ+U,2*(U-theta)));
   if(val>0)t=min(t,divu(expu(val),theta));
 }
 prob=min(t,U);return up(r,divu(max(t,U),a+max(t,U)));
}
I staticcost(I T,I x,I u,I d,I B,I lam,int extra){
 I P=T+up(x,pos(d)), M=pos(P-dn(u,pos(-d)));
 if(!M)return 0;
 I W=T+x+B*extra,r=U;
 r-=divd(logd(T+x,P),x);
 r-=divd(logd(P,M),u);
 r-=divd(logd(W,T+x),B);
 if(r<=0)return 0;
 I prob=U; I z=positivepart(r,W,B,lam,prob);
 I slope=T?u:x;
 I answer=up(divu(M,slope),U-expd(up(slope,z)));
 if(d>0&&T){
  I cross=divd(logd(T+dn(x,d),T),x);
  if(cross>z)answer=min(answer,up(divu(M,x),U-expd(up(x,z))));
  else answer=min(answer,d+up(divu(T,u),U-expd(up(u,z-cross))));
 }
 return min(P,up(prob,answer));
}
I earlypt(I l,I h,I x,I B,int m){
 I lam=l-U,u=min(x,divd(old,h));
 I d=U+x-C,s=up(x,pos(d));
 auto t=low(h,x,m*2,2);I add=min(x,divu(old,l));I capT=2*t.mean+s+add;
 auto pp=dist(t.v,t.mass,(8+4*(h/U+1))*m);
 I result=capT;
 Low high=lowint(l,x,B);
 I prob=U-expu(high.q1);

 for(int j=0;j<(int)pp.size();++j)if(pp[j]){
   I T=j*U/m+add,sub=T+s;
   for(int k=0;k<2;k++)if(k?prob:prob<U){
    I f=staticcost(T,x,u,d,B,lam,k);

    sub-=up(k?prob:U-prob,f);
   }
   result-=dn(pp[j],pos(sub));
 }
 assert(result>=0);
 return result;
}
I early(I l,I h,I B,int m,int F){
 // Below p/v no fresh predecessors. Never drop the mark and then charge it.
 I z=divu(old,l),x=min(B,divd(old,h));
 I a=min(B,z);
 I d=pos(U+a-C-expd(a)-expd(z)),answer=(up(d,d)+1)/2;
 if(l<V0)return answer;
 
 while(x<B){I y=min(B,x+U/F);answer+=up(y-x,earlypt(l,h,y,B,m));x=y;}
 return answer;
}
int main(int argc,char**argv){
 assert(argc==3);


 int typ=atoi(argv[1]);C=atoll(argv[2])*1000000LL;

 cin>>old; int n;cin>>n;for(int i=0;i<n;i++){I l,h,b;cin>>l>>h>>b;bands.push_back({l,h,b});}
 I l,h,b;int m,F;
 while(cin>>l>>h>>b>>m>>F){
  cout<<(typ?late(l,h,b,m,F):early(l,h,b,m,F))<<'\n';
 }
}
