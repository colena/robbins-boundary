// Standalone certificate for the Poisson initial cutoff in Robbins' problem.
// g++ -O3 -march=native -std=c++17 Rank.cpp -o Rank && ./Rank
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>
#include <cmath>
#include <map>
#include <limits>
using namespace std;
// All signed dyadic enclosures use unit 2^-52. An interval containing
// an upper estimator of rank cost is read at its RIGHT endpoint only.
// The executable prices strategies, not the entire unrestricted optimum.
using I=int64_t;
using J=__int128_t;
constexpr int bits=52;
constexpr I Q=1LL<<bits;
static_assert((-3LL>>1)==-2);
I narrow(J x){assert(x>=numeric_limits<I>::min()&&x<=numeric_limits<I>::max());return I(x);}
I mul(I x,I y){return narrow((J(x)*y)>>bits);}
I divlow(I a,I b){assert(b>0);return narrow((J(a)*Q-(a<0?b-1:0))/b);}
struct R{
   I l,h;
   R(I a=0):l(a*Q),h(a*Q){}
   R(I a,I b):l(a),h(b){assert(a<=b);}
   double dbl()const{return double(l)/Q;}
};
R operator+(R a,R b){return {a.l+b.l,a.h+b.h};}
R operator-(R a,R b){return {a.l-b.h,a.h-b.l};}
R operator*(R a,R b){
   if(a.l>=0&&b.l>=0)return {mul(a.l,b.l),-mul(-a.h,b.h)};
   return {min({mul(a.l,b.h),mul(a.l,b.l),mul(a.h,b.l),mul(a.h,b.h)}),
     -min({mul(-a.l,b.h),mul(-a.l,b.l),mul(-a.h,b.l),mul(-a.h,b.h)})};
}
R operator/(R a,R b){assert(b.l>0);
    return {divlow(a.l,a.l<0?b.l:b.h),-divlow(-a.h,a.h<0?b.h:b.l)};
}
R exact(I x){return R(x,x);}
R frac(I a,I b){return {narrow((J(a)*Q)/b),narrow((J(a)*Q+b-1)/b)};}
R pos(R a){return {max(I(0),a.l),max(I(0),a.h)};}
R expm(R a){ // e^-a on 0<=a<=1
    assert(a.l>=0&&a.h<=Q);
    R s=1,t=1;
    for(int i=1;i<=20;i++){t=t*a/i; s=i%2?s-t:s+t;}
    return pos(R(s.l-1,s.h));  // 1/21! < 2^-52
}
I scale(R p,I a){return mul(a,a>=0?p.l:p.h);}
ostream& operator<<(ostream&o,R x){return o<<"["<<(long double)x.l/Q<<","<<(long double)x.h/Q<<"]";}
// The tail is a mixture of tentative-width uniforms and a terminal
// hyperbolic rule. The forward calculation retains lower width masses.
struct Policy{
    R fresh;
    vector<R> w; vector<I> wt;
    R r;
    R terminal()const{return exact(Q-accumulate(wt.begin(),wt.end(),I(0)));}
    R slope()const{R c=terminal()*r/3;for(unsigned i=0;i<w.size();i++)c=c+exact(wt[i])/w[i];return c;}
    R above(R x)const{  // integral_x^infty P(Y>z) dz
       R v=x*r;
       R z=v.h<=2*Q? R(2)/r-x+r*x*x/6 : R(4)/(3*r*r*x);
       assert(v.h<=2*Q||v.l>=2*Q);
       z=z*terminal();
       for(unsigned i=0;i<w.size();i++){R a=pos(w[i]-x); z=z+exact(wt[i])*a*a/(2*w[i]);}
       return z;
    }
};
using Vec=vector<I>;
struct Affine{
   R a;
   vector<R> h;
   Affine(int m=0):h(m){}
};
struct State{array<unsigned char,10> bin{};int k=0;unsigned mask=0;};
struct DP{
   int M,K,N,n;
   R r,L,dt;
   vector<R>w,mid,q;
   vector<Affine> base;
   vector<vector<Affine>> trial;
   vector<vector<R>> pr;
   vector<int> def,next;
   vector<State> s;
   vector<unsigned char> best;
   int dest(int i,int j)const{return next[i*M+j];}
   DP(int m,int k,int steps,R p,R rem):M(m),K(k),N(steps),r(rem),L(R(2)/r),dt((1-r)/steps),w(m+1),mid(m),q(m+1),base(N+1,Affine(m)),trial(N,vector<Affine>(m+1,Affine(m))),pr(M,vector<R>(K+1)),def(N){
       assert(M<32&&K<10);
       for(int j=0;j<=M;j++){
          w[j]=p+(L-p)*frac(j*(M+j),2*M*M);
          q[j]=expm(w[j]*dt);
          if(j==0)continue;
          int b=j-1;mid[b]=(w[b]+w[j])/2;
          R lam=(w[j]-w[b])*dt;
          pr[b][0]=expm(lam);
          for(int h=1;h<=K;h++)pr[b][h]=pr[b][h-1]*lam/h;
       }
       base[N].a=R(7)/3+(1-r)*R(2)/(3*r);
       for(int i=0;i<M;i++)base[N].h[i]=1-r*mid[i]/3;
       for(int t=N;t-->0;){
          auto& f=base[t+1]; R c=f.a;
          R rem=1-t*dt;
          auto d=[&](int j){return abs(((rem-dt/2)*w[j]).dbl()-1.94);};
          for(int j=M;j>=0;j--){
             if(d(j)<d(def[t]))def[t]=j;
             auto &a=trial[t][j];R e=1-q[j];
             a.a=(1+rem*w[j]-q[j]*(1+(rem-dt)*w[j]))/2+q[j]*c;
             for(int b=0;b<M;b++)a.h[b]=q[j]*f.h[b]+(b<j?e*(1-mid[b]/w[j]):R(0));
             if(j)c=c+dt*(w[j]-w[j-1])*f.h[j-1];
          }
          base[t]=trial[t][def[t]];
       }
       map<array<unsigned char,10>,int> ids;
       s.push_back({});
       for(int i=0;i<int(s.size())&&s[i].k<K;i++){
          for(int j=0;j<M;j++){
             State x=s[i]; int h=x.k++;
             while(h>0&&x.bin[h-1]>j){ x.bin[h]=x.bin[h-1]; --h;}
             x.bin[h]=j;x.bin[9]=x.k;x.mask|=1u<<j;
             auto k=ids.emplace(x.bin,s.size());
             if(k.second)s.push_back(x);
             next.push_back(k.first->second);assert(k.first->second>i);
          }
       }
       n=s.size(); if(M==15)best.resize(N*n);
   }
   // Candidate rules for the terminal menu. No floating-point price is
   // used in the directed evaluation.
   template<class Penalty>
   void propose(Penalty g){
      vector<double> val(n),tmp(n),out(n);
      double suff=g(M+1);
      for(int t=N;t-->0;){
        tmp=val;fill(out.begin(),out.end(),-1e50);
        int f=def[t];
        auto now=[&](int j){double p=q[j].dbl();return p*suff+(1-p)*g(j);};
        for(int j=M;j>=0;j--){
           if(j<M)for(int i=0;i<n;i++){
              double a=tmp[i]*pr[j][0].dbl();int u=i;
              for(int r=1;r<=K-s[i].k;r++){u=dest(u,j);a+=tmp[u]*pr[j][r].dbl();}
              tmp[i]=a;
           }
           auto &c=trial[t][j];
           double d=(base[t].a-c.a).dbl()+now(f)-now(j);
           double h[256];
           for(int b=0;b<M;b++)h[b]=(base[t].h[b]-c.h[b]).dbl();
           for(int i=0;i<n;i++){
              auto &x=s[i];double a=d+q[j].dbl()*tmp[i];
              for(int r=0;r<x.k;r++)a+=h[x.bin[r]];
              if(a>out[i]){out[i]=a;best[t*n+i]=j;}
           }
        }
        suff=now(f);swap(val,out);
      }
   }
   // fixed action table, or optimise with prices for one initial point and an extra terminal gain.
   R price(bool opt,Vec val,R p=R(0)){
      Vec tmp(n),out(n),charged(n),full(n);
      int freeN=int(next.size())/M;
      R suff=opt?1-p*r/3:R(0);
      for(int t=N;t-->0;){
        if(opt)cerr<<"stage "<<t<<" "<<double(val[0])/Q<<endl;
        tmp=val;fill(out.begin(),out.end(),opt?0:-100*Q);
        if(opt)for(int i=freeN;i<n;i++)full[i]=mul(q[M].l,val[i]);
        auto now=[&](int j){return opt?q[j]*suff+(1-q[j])*pos(1-p/w[j]):R(0);};
        R upd=now(def[t]);
        for(int j=M;j>=0;j--){
          if(j<M)for(int i=0;i<n;i++){
             I no=opt?mul(pr[j][0].l,tmp[i]):scale(pr[j][0],tmp[i]);int u=i;I a=no;
             for(int h=1;h<=K-s[i].k;h++){u=dest(u,j);a+=opt?mul(pr[j][h].l,tmp[u]):scale(pr[j][h],tmp[u]);}
             tmp[i]=a;charged[i]=a-no;
          }
          auto &c=trial[t][j];
          I d=(base[t].a-c.a+upd-now(j)).l;
          I h[256];
          for(int b=0;b<M;b++)h[b]=(base[t].h[b]-c.h[b]).l;
          // Basic action j can also take the first hit in bin j when
          // it precedes all older bin values in the increasing order.
          // d0 = P, both = Q, d1 = Q-P in the notation of the paper.
          // tau below is the unnormalised Q*tau of that notation.
          I base1=0,delta[256]={},take[16]={};
          if(opt&&j<M){
             R dx=w[j+1]-w[j];
             R d0=q[j]*(1-pr[j][0]);
             R both=dx/w[j+1]*(1-q[j+1]);
             R d1=pos(both-d0);
             auto& f=base[t+1];
             R b=f.a+suff;
             for(int z=j+1;z<M;z++)b=b+dt*(w[z+1]-w[z])*f.h[z];
             R L0=1+(1-p/w[j])+(1-(t+1)*dt)*w[j]/2;
             base1=(d0*b+q[j]*dt*dx*f.h[j]+d1*L0).l;
             for(int z=0;z<M;z++){
                R c=d0*f.h[z];
                if(z<j)c=c+d1*(1-mid[z]/w[j])-both;
                delta[z]=c.l;
             }
             R tau=dx*(1-q[j+1]*(1+dt*w[j+1]))/(w[j+1]*w[j+1]);
             for(int z=1;z<=K;z++)take[z]=(2*both+((1-t*dt)*both-tau)*(w[j]+dx/(z+2))).h;
          }
          for(int i=0;i<n;i++)if(opt||j==best[t*n+i]){
             I a=d+(opt?(i<freeN?mul(q[j].l,tmp[i]):full[i]):scale(q[j],tmp[i])); auto &x=s[i];
             for(int r=0;r<x.k;r++)a+=h[x.bin[r]];
             if(opt&&j<M&&(x.mask&(1u<<j))){
                int z=0;for(int r=0;r<x.k;r++)z+=x.bin[r]==j;
                if(z){
                  I adjust=base1-take[z]+mul(-charged[i],q[j].h);
                  for(int r=0;r<x.k;r++)adjust+=delta[x.bin[r]];
                  if(adjust>0)a+=adjust/(1+z);
                }
             }
             if(opt)out[i]=max(out[i],a);else out[i]=a;
          }
        }
        suff=upd;swap(val,out);
      }
      if(opt)cout<<"Baseline price "<<base[0].a+suff<<" lower saving numerator "<<val[0]<<endl;
      return base[0].a+suff-exact(val[0]);
   }
   // Forward pass. The mass above the cap follows the entire scheduled
   // sequence, including its ordinary acceptances.
   Policy eval(){
      R upper=price(false,Vec(n));
      Vec mass(n),probs(M+1),pass(n);
      mass[0]=Q;I over=0;
      for(int t=0;t<N;t++){
         fill(pass.begin(),pass.end(),0);
         I more=mul(over,q[def[t]].l);
         probs[def[t]]+=mul(over,Q-q[def[t]].h);
         for(int j=0;j<=M;j++){
            for(int i=0;i<n;i++)if(mass[i]&&j==best[t*n+i]){
               probs[j]+=mul(mass[i],Q-q[j].h);
               pass[i]+=mul(mass[i],q[j].l);
            }
            if(j<M)for(int i=n;i-->0;)if(pass[i]){
               I p=pass[i];int u=i;I upsum=pr[j][0].h;
               pass[i]=mul(p,pr[j][0].l);
               for(int h=1;h<=K-s[i].k;h++){
                  u=dest(u,j);pass[u]+=mul(p,pr[j][h].l);upsum+=pr[j][h].h;
               }
               more+=mul(p,max(I(0),Q-upsum));
            }
         }
         over=more;swap(mass,pass);
      }
      assert(accumulate(probs.begin(),probs.end(),I(0))<=Q);
      return {upper,w,probs,r};
   }
};
struct Cell{R prob,avg;};
// A capped Poisson count. In the last cell E[N | N>=k] is
// a*Pr(N>=k-1)/Pr(N>=k).
vector<Cell> law(R a,int k){
    int m=1;while(a.h>m*Q)m++;
    R p=1;for(int i=0;i<m;i++)p=p*expm(a/m);
    R rem=1;vector<Cell> v;
    for(int i=0;i<k;i++){
       v.push_back({p,i});
       rem=rem-p;
       if(i+1==k)v.push_back({rem,a*(rem+p)/rem});
       p=p*a/(i+1);
    }
    return v;
}
// After integrating all high-count reports, the gain is affine
// in the known conditional mean sum of lower heights.
struct Line{I a=0,b=0;I at(I x)const{return a+mul(x,b);}};
vector<Line> menu(){
   vector<Policy> pol;pol.push_back({R(7)/3,{},{},1});
   for(int z:{200,220,240}){
     DP d(15,5,18,frac(z,100),frac(7,25));
     for(double g:{1.,2.,3.,5.})
     for(double u:{1.,4.,7.,11.})for(double point:{0.,2.24,2.68,3.1}){
       d.propose([&](int j){
          double w=j<=d.M?d.w[j].dbl():0;
          double a=point?2.:0.;
          return w?g*(w-2)*(w-2)/(2*w)-u/w+a*max(0.,1-point/w):g*(2/.28-2+2*.28/3)-u*.28/3+a*(1-.28*point/3);
       });
       pol.push_back(d.eval());
     }
   }
   const int ends[]={200,218,250,290,345,410,520,700,1000};
   const int cap[]={2,2,2,3,3,4,5,6};
   constexpr int n=8;
   vector<Cell> counts[n];
   vector<Vec> h(n);Vec slope,ab;
   for(int j=0;j<n;j++)counts[j]=law(frac(3*(ends[j+1]-ends[j]),100),cap[j]);
   for(auto& a:pol){
      ab.push_back((a.fresh+3*a.above(10)).h);
      slope.push_back(a.slope().l);
      for(int j=0;j<n;j++){
         R x=frac(ends[j],100), y=frac(ends[j+1],100);
         h[j].push_back(((a.above(x)-a.above(y))/(y-x)).h);
      }
   }
   int m=ab.size();vector<Line> res;

   vector<Vec> bills[n];
   for(int j=0;j<n;j++)for(auto c:counts[j]){
      Vec v;for(int i=0;i<m;i++)v.push_back(-mul(-c.avg.h,h[j][i]));bills[j].push_back(v);
   }
   Vec tmp=ab;
   for(int u=0;u<=28;u++)res.push_back({frac(13,3).l,-frac(1,3).h});
   auto fun=[&](auto &&self,int j,R prob)->void{
         if(j==n){
            for(int u=0;u<=28;u++){
               int k=0;I a=tmp[0]-(u*slope[0])/2;
               for(int i=1;i<m;i++)if(I x=tmp[i]-(u*slope[i])/2;x<a){a=x;k=i;}
               res[u].a+=mul(-tmp[k],prob.h);
               res[u].b+=mul(slope[k],prob.l);
            }
            return;
         }
         for(int z=0;z<int(counts[j].size());z++){
            for(int i=0;i<m;i++)tmp[i]+=bills[j][z][i];
            self(self,j+1,prob*counts[j][z].prob);
            for(int i=0;i<m;i++)tmp[i]-=bills[j][z][i];
         }
   };
   fun(fun,0,1);
   for(int u=0;u<=28;u++){
      auto q=res[u];
      cout<<"report "<<u<<"/2 : "<<(double)q.a/Q<<" "<<(double)q.b/Q<<" "<<(double)q.at(u*Q/2)/Q<<endl;
   }
   return res;
}
int main(){
   cout<<setprecision(16);
   vector<Line> lines=menu();
   constexpr int M=20,K=8,N=60;
   R p=frac(1691600000,1000000000);
   DP d(M,K,N,p,frac(1,4));
   cout<<"states "<<d.n<<" size "<<M<<" "<<K<<" "<<N<<endl;
   Vec v(d.n);
   for(int i=0;i<d.n;i++){
      auto &s=d.s[i];R z=p;
      for(int j=0;j<s.k;j++)z=z+d.mid[s.bin[j]];
      z=z*d.r;
      for(auto l:lines)v[i]=max(v[i],l.at(l.b>=0?z.l:z.h));
   }
   R val=d.price(true,v,p);
   // May vary at tied proposal costs. The asserted decimal ceiling is sufficient.
   assert(val.h<frac(26913408408,10000000000LL).l);
   cout<<"singleton upper "<<val<<" target "<<(p+1)<<" margin "<<(p+1-val)<<endl;
   cout<<"Numerator "<<val.h<<" denominator "<<Q<<endl;
   
}
