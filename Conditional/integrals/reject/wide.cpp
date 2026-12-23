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

I refmean(I v,I x){
 I corr=0;
 for(auto b:bands)if(v>b.l)corr+=dn(dn(b.B,b.B),min(b.h,v)-b.l)/6;
 return 4*U/3+Kd(x)-x+dn(v-U,2*U-x)+divd(corr,v);
}
map<pair<I,int>,Records> library;
map<Records*,I> lowerprice;
void load(string name,int upper,int shift){
 ifstream f(name); I z,l,h,a,b;int id;
 while(f>>z>>id>>l>>h>>a>>b){
    Kernel g;g.r=convert(28*U/100);g.cost=D(l,h);g.tail=D(a,b);
    for(int j=0;j<=upper;j++){I w;f>>w>>l>>h;assert(f);g.tent.emplace_back(D(w),D(l,h));}
    auto key=make_pair(z,id+shift);auto pos=library.emplace(key,Records(z,g)); assert(pos.second); lowerprice[&pos.first->second]=g.cost.low();
 }
 assert(f.eof()&&!library.empty());
}
// Shared terminal replacement starts at W=.72. Its independent upper
// region begins at D=2/.28. Only points below floor(D) enter the test.
constexpr I rem=28*U/100;
constexpr I cap=2*U*100/28;
const int grid=200;
const I step=U/grid;
struct Envelope {
 I intercept, slope, live;
 V rates;
 Envelope(I z, vector<int> ids):intercept(4*U/3+Kd(z)-z),slope((U+2)/3),live(dn(rem,rem)),rates(grid+1) {
   vector<Records*> choices;
   for(int id:ids)if(library.count({z,id})){
      auto &g=library.at({z,id});
      choices.push_back(&g);
      slope=max(slope,g.c.high());live=min(live,g.tail.low());
   }
   // Recover lower endpoints of the cost and use a common affine slope.
   for(auto *q:choices)intercept=min(intercept,lowerprice.at(q)-z-up(z,q->c.high()));
   assert(slope<U&&live>0&&live<=dn(rem,rem));
   for(I p=z;p<cap;){
     I end=min(cap,p+U/100); I val=Kd(end);
     for(auto *q:choices){
        auto &g=*q;
        // convex piecewise linear tail, the final knot at 2/r is included.
        int b=0;D t=convert(end);
        while(b+1<(int)g.w.size()&&g.w[b+1].h<=t.l)b++;
        assert(b+1<(int)g.w.size()&&g.w[b].h<=t.l);
        D y=g.g[b+1]+(g.g[b]-g.g[b+1])*(g.w[b+1]-t)/(g.w[b+1]-g.w[b]);
        val=min(val,y.low());
     }
     assert(val>=0&&val<=U);
     rates[val/step]+=end-p;p=end;
   }
 }
};
vector<pair<I,I>> costs;
// Distribution of the predecessor height sum, rounded up.
V lows(I h,I z){
 V rate(1+(z+step-1)/step);
 I upper=0;
 for(I a=0;a<z;a+=step){
   auto t=lowint(h,a,min(a+step,z));
   rate[a/step+1]=t.q1;upper+=t.q2;
 }
 return fast_dist(rate,upper,10*grid);
}
// Old process in the terminal scale. Each row bounds a feasible strategy.
using Trial=array<I,9>;
vector<Trial> plans;
V experiment,savings;
I lowprod(I a,I b){assert(a>=0);return b>=0?dn(a,b):-up(a,-b);}
I rootceil(J n){
    I x=sqrt((long double)n);
    while(J(x)*x<n)x++;
    while(x>0&&J(x-1)*(x-1)>=n)x--;
    return x;
}
struct Scores{
    V b,x,y,z,t;
    vector<J> cred;
    I emax=0;
    void insert(I v,I i,I j,I k,I q){
        if(!v)return;
        I best=0;int id=-1;
        for(int a=0;a<(int)b.size();a++){
          I gain=b[a]+i*x[a]+j*y[a]+k*z[a]+q*t[a];
          if(gain>best){best=gain;id=a;}
        }
        if(id<0)return;
        I f=plans[id][0]-(i*g[0]+j*g[1]+k*g[2]+q*g[3]);
        // Use the independent omitted tail or ignore it.
        I sh=f-pos(bias),net=pos(best-debt);
        int u=experiment.size()-1;
        auto last=[&](I p){return int(lower_bound(experiment.begin(),experiment.end(),p)-experiment.begin());};
        int n=last(f),m=last(f-best),a=last(sh),c=last(sh-net);
        assert(n<=u&&a<=u);
        cred[n]+=J(best)*v;
        for(int d=min(m,c);d<n;d++){
           I b1=best-pos(f-experiment[d]);
           I b2=net-pos(sh-experiment[d]);
           I amount=pos(max(b1,b2));cred[d]+=J(amount)*v;cred[d+1]-=J(amount)*v;
        }
    }
    I g[4],bias,debt;
};
V pois(I l,I w){
    I lo=divd(dn(l-U,w),rem),hi=divu(up(l-U,w),rem);
    V rates(2);rates[1]=lo;
    return fast_dist(rates,hi,200);
}
I unit=U/1000;
V cuts={2000,2500,3100,4100,6000,9000,14000};
void project(I l,I h,array<int,5> a,bool tail){
    I lam=divd(l-U,rem),lamU=divu(l-U,rem),extra=divu(h-l,rem);
    Scores s;
    V p[4];I w[4],base[4];
    for(int j=0;j<4;++j){
        I x=cuts[a[j]]*unit,y=cuts[a[j+1]]*unit;w[j]=y-x;
        p[j]=w[j]?pois(l,w[j]):V{U};
        base[j]=w[j]?divd(pos(4*divd(U,x)/3-(4*divu(U,y)+2)/3),w[j]):0;
        s.g[j]=dn(6*U/10,Kd(y));
    }
    I edge=cuts[a[4]]*unit;
    // .6 K on the discarded independent high region.
    I mean=divd(dn(8*U/10,lam),edge);
    I var=divu(up(64*U/100,lamU),3*dn(edge,dn(edge,edge)));
    I sig=rootceil(J(var)*U);
    s.bias=tail?pos(mean-4*sig):0;
    s.debt=s.bias?(sig+9999)/10000:0;
    for(auto &u:plans){
       I de=4*divd(U,edge)/3-u[2];
       for(int k=a[4];k<6;k++)de-=up((cuts[k+1]-cuts[k])*unit,u[k+3]);
       I bonus=u[0]+lowprod(de<0?lamU:lam,de)-up(extra,pos(u[1]-2*U/3));
       s.b.push_back(bonus);
       I co[4];
       for(int j=0;j<4;j++){
         I total=0;
         for(int k=a[j];k<a[j+1];k++)total+=up((cuts[k+1]-cuts[k])*unit,u[k+3]);
         co[j]=w[j]?base[j]-divu(total,w[j]):0;
       }
       s.x.push_back(co[0]);s.y.push_back(co[1]);s.z.push_back(co[2]);s.t.push_back(co[3]);
    }
    s.cred.resize(experiment.size());
    for(int i=0;i<int(p[0].size());i++)if(p[0][i]){
      for(int j=0;j<int(p[1].size());j++){
        I q=dn(p[0][i],p[1][j]);if(!q)continue;
        for(int k=0;k<int(p[2].size());k++){
          I w=dn(q,p[2][k]);if(!w)continue;
          for(int d=0;d<int(p[3].size());d++)s.insert(dn(w,p[3][d]),i,j,k,d);
        }
      }
    }
    // The constant contributions start at n. Partial ones above must be pointwise.
    for(auto q:s.cred)assert(q>=0);
    I run=0;
    for(int i=0;i<(int)experiment.size();i++){
       run+=I(s.cred[i]/U);
       savings[i]=max(savings[i],run);
    }
}
#include "more.inc"
void freeze(I l,I h){
    if(!experiment.size()){
      for(I x=-20000;x< -5000;x+=500)experiment.push_back(x*unit);
      for(I x=-5000;x< -1500;x+=100)experiment.push_back(x*unit);
      for(I x=-1500;x< -300;x+=25)experiment.push_back(x*unit);
      for(I x=-300;x< -50;x+=5)experiment.push_back(x*unit);
      for(I x=-50;x<=60;x++)experiment.push_back(x*unit);
    }
    savings.assign(experiment.size(),0);
    expand(l,h,{7,8,8,7,6,5});
    assert(is_sorted(savings.begin(),savings.end())&&savings.back()<U);
}

I gain(Envelope& e,I l,I h,I z){
 // All retained rows have positive residual survival.
 V rate=e.rates;I upper=0;
 for(int i=1;i<=grid;i++){
   upper+=up(l-U,rate[i]);rate[i]=dn(l-U,rate[i]);
 }
 rate[0]=0;
 V pp=fast_dist(rate,upper,6*grid),nn=lows(h,z);
 V cdf(nn.size()+1);
 for(size_t j=0;j<nn.size();j++)cdf[j+1]=cdf[j]+nn[j];
 I total=0,prev=0;

 for(int d=0;d<int(experiment.size());d++){
   I thresh=experiment[d],best=savings[d];
   if(best<=prev)continue;
   I x=thresh>=0?up(e.live,thresh):-dn(e.live,-thresh);
   I prob=0;size_t j=0;
   for(size_t k=0;k<pp.size();k++)if(pp[k]){
     I margin=e.intercept+I(k)*step;
     while(j<nn.size()&&margin>=x+up(e.slope,I(j)*step))++j;
     prob+=dn(pp[k],cdf[j]);
   }
   total+=dn(dn(e.live,best-prev),prob);
   prev=best;
 }
 return total;
}
int main(){
 load("../shared/conditional.txt",15,0);
 load("../shared/plans.txt",16,50);
 load("../shared/deep.txt",15,100);
 ifstream f("support.txt");Trial a;
 while(f>>a[0]){for(int i=1;i<int(a.size());i++){f>>a[i];assert(f);}plans.push_back(a);}
 assert(f.eof()&&plans.size()==140);
 ifstream extra("lines.txt");
 while(extra>>a[0]){for(int i=1;i<int(a.size());i++){extra>>a[i];assert(extra);}plans.push_back(a);}
 assert(extra.eof()&&plans.size()==246);
 int k;cin>>k;while(k--){Band p;cin>>p.l>>p.h>>p.B;bands.push_back(p);}
 I l,h,B;int F;
 map<pair<vector<int>,I>,Envelope> cache;
 while(cin>>l>>h>>B>>F){
    I all=0,v=(l+h)/2;
    freeze(l,h);
    for(int phase=0;phase<2;phase++){
      I y=phase?2*U:B,last=phase?5*U/2:2*U;
      while(y<last){
         I z=min(last,y+U/F);
         #include "menu.inc"
         auto &e=cache.try_emplace({ids,z},z,ids).first->second;
         I bonus=gain(e,l,h,z);
         all+=dn(z-y,bonus);y=z;
      }
    }
    cout<<l<<" "<<h<<" "<<B<<" "<<all<<" "<<savings.back()<<endl;
 }
}
