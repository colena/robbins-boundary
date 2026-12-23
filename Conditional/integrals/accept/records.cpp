#ifdef NDEBUG
#error Assertions required
#endif
#include "basis.hpp"
const I C=2301729*1000000LL, Cf=2303160*1000000LL;
V kval(381);
constexpr int N=160,M=64,A=128,NY=100,nd=7;
constexpr I dt=U/N,dy=U/NY;
constexpr I divs[nd]={64,32,16,8,4,2,1};
I tail[N][A+1];
void init_shot(){
 ifstream f("law.txt");
 for(auto &row:tail)for(I &p:row){f>>p;assert(f);}
}
I surcharge[361];
I surcharge_rate(I z){I j=(z*120+U-1)/U;return j>360?0:surcharge[max(121LL,j)];}
I jmin(I z){
 int j=(200*z+U-1)/U;
 return max(Cf+expd(z),C+(j<=380?kval[j]:0LL));
}
struct Col{
 V heights,level,prob,weighted;
 void add(I a,I b){
   if(!a) return;
   assert(level.empty()||a<=level.back());
   level.push_back(a);prob.push_back(b+(prob.size()?prob.back():0));
   heights.push_back(a+(heights.size()?heights.back():0));
   weighted.push_back(dn(a,b)+(weighted.size()?weighted.back():0));
 }
 I cum(const V&v,int n)const{return n?v[n-1]:0;}
 pair<I,I> take(I cap,int skip=0)const{
   int m=level.size();
   if(m<=skip||cap<=0)return {0,0};
   int h=max<int>(skip,lower_bound(level.begin(),level.end(),cap,greater<I>())-level.begin());
   I money=cap*(h-skip)+heights.back()-cum(heights,h);
   I gain=dn(cap,cum(prob,h)-cum(prob,skip))+weighted.back()-cum(weighted,h);
   return {up(dt,up(dy,money)),dn(dt,dn(dy,gain))};
 }
};
constexpr int rate=400,length=2*rate;
struct Income{
 I mass[length+1]={},vl[length+1]={},rem[length+1]={};
 void add(I y,I p){
   if(y<=0||!p)return;
   int k=int(min<I>(length,y*rate/U));
   if(k==length){mass[length]+=p;return;}
   I a=dn(p,rate*y-k*U);
   mass[k+1]+=a;mass[k]+=p-a;
 }
 void finish(){
   I p=0;for(int j=length;j>0;--j){p+=mass[j];rem[j-1]=p;}
   for(int j=1;j<=length;++j)vl[j]=vl[j-1]+rem[j-1]/rate;
 }
 I value(I cap)const{
   if(cap>=2*U)return dn(dt,dn(dy,vl[length]));
   int j=rate*cap/U;
   return dn(dt,dn(dy,vl[j]+dn(rem[j],cap-j*(U/rate))));
 }
};
struct Row{Col above;Income income;};
// Lower band. The deterministic allowance is the record allowance.
// The optional rank payments use the next higher multiple of 0.2 as gate.
struct Bottom{
  Col col[N][11];
  Bottom(I x,I th){
    for(int i=0;i<N;i++){
       I t=(i+1)*dt,rr=U-i*dt,rx=up(x,rr);
       I ex=expd(rx),more=dn(rx,surcharge_rate(rx));
       for(I y=dy;y<=x;y+=dy){
           I z=up(rr,y),p=jmin(z)-U-z;
           I g=dn(U-th,pos(p))+dn(th,pos(p+ex+more));
           if(!g)continue;
           I rec=expd(up(t,y)),w=expd(z);
           for(I q=1;q<=10;q++){
               I a=q*(U/5),mu=dn(t-dt,pos(y-dy-a)),prob=rec;
               I total=rec;
               for(int h=1;mu>0;h++){
                   prob=dn(prob,mu)/h;if(!prob)break;
                   I loss=h*(U-w);
                   I ind=(loss*M+w-1)/w;
                   I survival=ind>A?0:tail[i][ind];
                   I part=divd(pos(g-loss),g);
                   I coef=part+dn(U-part,survival);
                   if(!coef)break;
                   total+=dn(prob,coef);
               }
               col[i][q].add(g,total);
           }
       }
    }
  }
};

struct Price{
 I x,th,d,dec;
 Row r[N];
 const Bottom &bot;
 Price(I x,I th,I d,int gmax,const Bottom &bot):x(x),th(th),d(d),dec(expu(dn(x,dt))),bot(bot){
   for(int i=0;i<N;i++){
      I t=(i+1)*dt,rr=U-i*dt;
      I rx=up(x,rr),jx=jmin(rx),ex=expd(rx),more=dn(rx,surcharge_rate(rx));
      Row& row=r[i];
      for(I y=x+dy;y<=4*U;y+=dy){
         I z=up(rr,y),w=expd(z),j=jmin(z),b=surcharge_rate(z);
         I a1=j-U-z,a2=max(j+ex+dn(rx,b),jx+w+dn(z,b))-2*U-z;
         auto pay=[&](I k,I loss=0){
             I extra=k*w/M-loss;
             return dn(U-th,pos(a1+extra))+dn(th,pos(a2+extra));
         };
         I full=pay(gmax);
         if(!full)break;
         row.above.add(full,0);
         I rec=expd(up(t,y));
         // Rank one. The full allowance is unchanged for every higher rank.
         for(int k=gmax;k>=0;k--){
             I q=pay(k);if(!q)break;
             I wt=tail[i][k]-(k==gmax?0:tail[i][k+1]);
             if(wt)row.income.add(q,dn(wt,rec));
         }
         // At rank h+1 use the position of the smallest earlier point.
         I mu=dn(t-dt,y-dy-x);
         I mid=max(w,expd(up(rr,(x+y)/2))),increase=dn(rx,b);
         for(int h=1;mu;h++){
             rec=dn(rec,mu)/h;if(!rec)break;
             I loss=h*(U-w);
             auto level=[&](int k,I bonus){
                 I ext=k*w/M-loss+bonus;
                 return min(full,dn(U-th,pos(a1+ext+increase))+dn(th,pos(a2+ext)));
             };
             if(!level(A,mid-w))break;
             assert(h<40);
             I rare=rec/(1LL<<h),common=rec-((rec+(1LL<<h)-1)/(1LL<<h));
             for(int k=A;k>=0;k-=4){
                 I best=level(k,mid-w);if(!best)break;
                 I wt=tail[i][k]-(k==A?0:tail[i][k+4]);
                 if(!wt)continue;
                 row.income.add(best,dn(wt,common));
                 row.income.add(level(k,0),dn(wt,rare));
             }
         }
      }
      row.income.finish();
   }
 }
 I bound(I m,int n,I deduction)const{
   I start=d-deduction;
   if(start<=-n*U)return 0;
   I cross=0,disc=(n==1?expu(dn(m,dt)):U);
   if(start<0)cross=divd(n*logd(n*U,n*U+start),m);
   I large=0,small=0,inc=0;
   int skip=(m+dy-1)/dy;
   for(int i=N-1;i>=0;--i){
      I t=(i+1)*dt,y;
      if(t<cross){
        I a=divu(U,expd((up(m,t)+n-1)/n));
        y=min(0LL,up(n*U+start,a)-n*U);
      }else{
        I a=divu(U,expd(up(x,t-cross)))-U;
        y=pos(start)+up(pos(start)+divu(m,x),a);
      }
      I big=pos(U-th-y);
      assert(big>=large+small);
      I lo=0,hi=0;
      auto &v=r[i];
      auto &low=bot.col[i][n==1?(m+U/5-1)/(U/5):1];
      if(n==1&&y<0&&int(low.level.size())>skip){
        I cap=pos(min(-y-small,big-large-small));
        I c=divd(cap,U+up(dt,(int(low.level.size())-skip)*dy));
        auto [a,b]=low.take(c,skip);
        lo=a;inc+=b;
        assert(small+lo<=-y&&lo+large+small<=big);
      }
      if(big>large+small+lo&&!v.above.level.empty()){
        I c=divd(big-large-small-lo,U+up(dt,I(v.above.level.size())*dy));
        hi=v.above.take(c).first;
        inc+=v.income.value(c);
        assert(hi+large+small+lo<=big);
      }
      large=hi+up(large,dec);small=lo+up(small,disc);
   }
   return inc;
 }
};
int main(int argc,char**argv){
 init_shot();
 
 ifstream in("prices.txt");
 for(I &p:kval){in>>p;p*=1000000;}assert(in);
 ifstream table("pairs.txt");
 for(int i=121;i<=360;i++){
   I k,a,b,c,d;table>>k>>a>>b>>c>>d;
   assert(table&&k==i-1&&d==max({a,b,c}));
   surcharge[i]=120*d/i;
 }
 for(int i=359;i>=121;--i)surcharge[i]=max(surcharge[i],surcharge[i+1]);
 int first=atoi(argv[1]),step=atoi(argv[2]);
 for(int ix=first;ix<=372;ix+=step){
    if(ix<180 || (ix%2 && ix>368))continue;
    I x=ix*U/200,off=kval[ix],dex=U+x-C;
    I last=min(399*U/400,divd(U-dex-2,U-off));
    for(I th:{0LL,last/2,last*4/5,last}){
       if(th&&x<12*U/10)continue;
       I d=dex-dn(th,off)-dn(U-th,Cf-C);
       auto lower=make_unique<Bottom>(x,th);
       vector<unique_ptr<Price>> cases;
       for(int cap:{0,24,64,128})cases.emplace_back(make_unique<Price>(x,th,d,cap,*lower));
       auto price=[&](I m,int n){
           I credit=0,lim=n*U+pos(d),inter[nd]={},initial=0;
           for(I q=0;q<lim;){
             for(int j=0;j<(q?2:6);j++){
                 I before=credit;
                 for(auto &g:cases)credit=max(credit,g->bound(m,n,before+q));
                 if(credit<=before)break;
             }
             if(!q)initial=credit;
             if(n>=2)break;
             q=min(lim,q+(q<U/200?U/1000:q<U/20?U/200:q<U/5?U/100:q<U/2?U/40:U/20));
             for(int k=0;k<nd;k++)inter[k]=max(inter[k],q-(credit-initial)*divs[k]);
           }
           cout<<ix<<" "<<th<<" "<<n<<" "<<m<<" "<<initial;
           if(n<2)for(auto h:inter)cout<<" "<<h;
           cout<<"\n";
       };
       if(!th&&dex>0)price(0,0);
       if(x>=12*U/10){
         set<I> list;for(int m:{10,20,25})for(I v=U/m;v<x+U/m;v+=U/m)list.insert(min(v,x));
         for(auto h:list)price(h,1);
       }
       if(!th){
         for(int n=2;n<=6;n++)for(I m=U/20;m<n*x+U/20;m+=U/20)price(m,n);
       }
    }
    cout.flush();
 }
}
