namespace fit {
constexpr int M=37,F=10;
using Vec=array<double,M>;
using Short=array<double,F>;
double edge[M+1];
struct Poly{
 double c=0;Vec l{};array<Vec,M> Q{};
 Vec mat(const Vec&x)const{
  Vec h{};
  for(int i=0;i<M;i++)for(int j=0;j<M;j++)h[i]+=Q[i][j]*x[j];
  return h;
 }
 Poly shift(const Vec&x)const{
   Poly p=*this;Vec h=mat(x);
   for(int i=0;i<M;i++){p.c+=(l[i]+h[i])*x[i];p.l[i]+=2*h[i];}return p;
 }
 void add(const Poly&x,double a){
   c+=a*x.c;
   for(int i=0;i<M;i++){
    l[i]+=a*x.l[i];
    for(int j=0;j<M;j++)Q[i][j]+=a*x.Q[i][j];
   }
 }
};
Vec delta(double a,double b){
 Vec z{};
 for(int i=0;i<M;i++){
  double l=edge[i],h=edge[i+1],s=min(b,max(a,2/h)),t=min(b,max(a,l?2/l:b));
  z[i]=-((s-a)*(h-l)+2*log(t/s)-l*(t-s));
 }return z;
}
map<double,Poly> fit;
double blend;
void load(const char*path,double weight){
 blend=weight;
 ifstream in(path,ios::binary);assert(in);
 int m,d,s;
 for(int* p:{&m,&d,&s})in.read((char*)p,4);
 assert(m==M&&d>=1&&s>0);
 in.read((char*)edge,8*(M+1));
 Poly p;
 for(int k=d-1;k>=0;--k){
   double base=ldexp(1.,-k-1);
   for(int n=0;n<s;n++){
     double l=base*(1+n/double(s)),h=l+base/s;
     Poly x;
     in.read((char*)&x.c,8);in.read((char*)x.l.data(),8*M);
     for(int i=0;i<M;i++){in.read((char*)x.Q[i].data(),8*(i+1));for(int j=0;j<i;j++)x.Q[j][i]=x.Q[i][j];}
     assert(in);
     Poly d;
     d.add(p.shift(delta(l,h)),(l/h)*(l/h));
     for(int t:{-1,1}){
       double u=.5*(l+h)+t*(h-l)/sqrt(12.);
       d.add(x.shift(delta(u,h)),(h-l)*u/(2*h*h));
     }
     p=d;fit[1/h]=p;
   }
 }
}
}
#include "extras.hpp"
struct Model{
 double c=0;
 fit::Short l{},insert{};
 array<fit::Short,fit::F> Q{},ins{};
 bool active=false;
 void setup(double q){
  auto it=fit::fit.lower_bound(v/q);if(it==fit::fit.end())return;
  active=true;
  double scale=it->first*q;
  fit::Vec d{};
  array<fit::Vec,fit::F> w{};
  double tot=0;
  for(int i=0;i<fit::M;++i){
   double left=fit::edge[i]/scale,right=fit::edge[i+1]/scale;
   auto overlap=[&](double x,double y){return max(0.,min(y,right)-max(x,left));};
   d[i]=-(scale-q)*overlap(0,W);
   double start=max(left,1.75/scale),stop=min(right,L);
   if(stop>start){w[0][i]=max(0.,scale*(stop-start)-1.75*log(stop/start));tot+=w[0][i];}
   for(int z=r;z<a;z++)w[1+z][i]=overlap(u[z],u[z+1])/(u[z+1]-u[z]);
   for(int z=0;z<H;z++)w[1+a+z][i]=overlap(g[z],g[z+1])/(g[z+1]-g[z]);
  }
  if(tot>1e-8)for(auto&el:w[0])el/=tot;
  auto p=it->second.shift(d);
  c=p.c;
  int D=1+a+H;
  for(int i=0;i<D;i++){
   auto qi=p.mat(w[i]);for(int k=0;k<fit::M;k++)l[i]+=p.l[k]*w[i][k];
   for(int j=0;j<D;j++)for(int k=0;k<fit::M;k++)Q[i][j]+=qi[k]*w[j][k];
   for(int j=r;j<a;j++){
     int k=upper_bound(fit::edge,fit::edge+fit::M+1,scale*(u[j]+u[j+1])/2)-fit::edge-1;
     assert(k>=0&&k<fit::M);
     insert[j]=p.l[k];ins[j][i]=2*qi[k];
   }
  }
  // Projection on the same low, active and high populations.
  using namespace kernel;
  double now=1/it->first;
  for(auto e:src){
    if(e.b>now*(1+1e-12))break;
    double coef=e.h*scale;
    auto group=[&](double l,double u){return (prim(u*coef)-prim(l*coef))*(1/(coef*(u-l)));};
    array<Pair,fit::F> f{},insertion{};
    double left=1.75/scale;
    if(L>left){
      f[0]=((prim(L*coef)-prim(left*coef))*(scale/coef)
           -(lprim(L*coef)-lprim(left*coef))*1.75)*(tot>1e-8?1./tot:1.);
    }
    for(int z=r;z<a;z++){
      f[1+z]=group(u[z],u[z+1]);
      insertion[z]=at(coef*(u[z]+u[z+1])/2);
    }
    for(int z=0;z<H;z++)f[1+a+z]=group(g[z],g[z+1]);
    auto vis=prim(W*coef)*((scale-q)/coef);
    // Shift component for transport, followed by removal of visible means.
    double A=0,B=0,C=0;
    for(int sign:{-1,1}){
      double t=e.h+sign*(e.b-e.a)/sqrt(12.);
      auto shift=tr(t/e.h)-tr(now/e.h)-vis;
      double wt=(e.b-e.a)*t/(2*now*now);
      c+=wt*(e.x*shift.w+e.y*shift.z+e.z*shift.w*shift.w);
      A+=wt*(e.x+2*e.z*shift.w);B+=wt*e.y;C+=wt*e.z;
    }
    for(int i=0;i<D;i++){
      l[i]+=A*f[i].w+B*f[i].z;
      for(int k=0;k<D;k++)Q[i][k]+=C*f[i].w*f[k].w;
      for(int k=r;k<a;k++)ins[k][i]+=2*C*f[i].w*insertion[k].w;
    }
    for(int k=r;k<a;k++)insert[k]+=A*insertion[k].w+B*insertion[k].z;
  }

 }
 void get(U key,const M& m,double inv,const double*adj,double*newadj)const{
  if(!active){for(int j=r;j<a;j++)newadj[j]=adj[j];return;}
  fit::Short n{};n[0]=m.n*inv;
  for(int j=r;j<a;j++)n[1+j]=ac(key,j);
  for(int j=0;j<H;j++)n[1+a+j]=hi(key,j);
  int D=1+a+H;double score=c;
  for(int i=0;i<D;i++)if(n[i]){
   double root=l[i]-Q[i][i];for(int j=0;j<D;j++)root+=Q[i][j]*n[j];score+=n[i]*root;
  }
  for(int j=r;j<a;j++){
   double z=score+insert[j];for(int i=0;i<D;i++)z+=ins[j][i]*n[i];
   newadj[j]=clamp(adj[j]*(1-fit::blend)+fit::blend*disc*z,0.,.30);
  }
 }
};
