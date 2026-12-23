#ifdef NDEBUG
#error Assertions required
#endif
#include "basis.hpp"
const I C=2301729*1000000LL;V kval(381);
const I Cf=2303160*1000000LL;
struct law{I p,m,q=0,l=0;};
vector<law> dataH[65];
law cloud(int H,I a){
  const auto& t=dataH[H];
  if(a<=0)return {U,t[0].m-a};
  if(J(40)*a>=I(t.size()-1)*U)return t.back();
  int i=40*a/U;I b=40*a-i*U;
  return {t[i].p,up(t[i].m,U-b)+up(t[i+1].m,b)};
}
I single(I T,I x,I u,I d,I B,I lam,int k,I x0,bool use=false,I endpoint=0){
 I W=T+x0+k*B, P=T+up(x,pos(d)),M=pos(P-dn(u,pos(-d)));
 if(!M)return 0;
 I r=U-divd(logd(T+x0,P),x)-divd(logd(P,M),u)-divd(logd(W,T+x0),B);
 if(r<=0)return 0;
 if(x0!=x)W+=1;// x0 rounded down for the sum of crossing times, up for the cloud
 I cross=d>0&&T?divd(logd(T+dn(x,d),T),x):0;
 auto f=[&](I t){
    if(t<=0)return 0LL;
    if(!T||t<cross)return up(divu(M,x),U-expd(up(x,t)));
    return (d>0?d:0LL)+up(divu(d>0?T:M,u),U-expd(up(u,t-cross)));
 };
 if(r<=U/1000||!lam)return min(f(r),P);
 auto bound=[&](I W,I B,I r,bool other){
 if(r<=U/1000)return min(f(r),P);
 I a=divd(6*lam,r);

 int h=max(2,min(64,int(sqrtl(8*(R(lam)/U)*(R(W)/U))+.5L)));
 if(h>19)h=h+(h%2);
 I best=P;
 auto one=[&](int h){
    I z=up(lam,B+(4*W+h-1)/h), D=a-z;
    law L=cloud(h,D);
    auto val=[&](I p,I m){
       if(!p||!m)return 0LL;
       I g=m;
       I s=up(r,divu(g,dn(a,p)+g));
       return up(p,f(s));
    };
    I price=val(L.p,L.m);
    if(price>=U/100000&&lam<=16*U){
        I total=0;
        auto& ls=dataH[h];
        for(int q:{10,30,70,140,240}){
            I i=max(h*5LL,(40*D+U-1)/U+q);
            if(i>=I(ls.size()))break;
            auto A=ls[i];
            I shift=i*U/40-D;
            assert(shift>=0);
            total+=val(pos(L.p-A.q),pos(L.m-A.l-dn(shift,A.q)));
            L={A.p,A.m+up(shift,A.p)};
        }
        price=min(price,total+val(L.p,L.m));
    }
    best=min(best,price);
 };
 one(h);
 if(other && best>=U/100000){
    if(h<19)one(h+1);
    if(h>2&&h<=20)one(h-1);
 }
 return best;
 };
 if(endpoint){
   I q=B+divu(endpoint,lam);
   I t=r-divd(logd(W+q,W),q);
   return bound(W+q,q,t,false);
 }
 I best=bound(W,B,r,true);
 if(use&&best>U/5000 && lam>=U/16 && best>=P/1000 && T<8*U && k<2){
    // Test a direct conditional bound by splitting off one spacing.
    constexpr int Rn=48;
    I total=0,E=0;
    for(int t=0;t<256;t++){
       I step= t<144?U/Rn:(t<216?U/24:U/10);
       E+=step;
       I q=B+divu(E,lam);
       I u=r-divd(logd(W+q,W),q);
       I cost=bound(W+q,q,u,false);
       total+=up(up(expu(E-step),U-expd(step)),cost);
       if(total>=best)break;
    }
    best=min(best,total+up(expu(E),min(P,f(r))));
 }
 return best;
}


// If the actual positive loss is >= a, the reserve for rejecting
// records can be evaluated at the lower target d-a.
struct Correction{
  static constexpr int M=7;
  static constexpr I divs[M]={64,32,16,8,4,2,1};
  I gamma=0,inter[M]={};
  I improve(I price,I upper)const{
      I best=price;
      for(int i=0;i<M;++i)best=min(best,(price*divs[i]+up(inter[i],upper)+divs[i])/(divs[i]+1));
      return best;
  }
};

map<tuple<I,I,int,I>,Correction> tables;
void read_credits(){
 ifstream f("credits.txt");I ix,th,m,g;int n;
 while(f>>ix>>th>>n>>m>>g){
    Correction a;a.gamma=g;
    if(n<2)for(I &k:a.inter)f>>k;
    assert(f);
    assert(tables.emplace(make_tuple(ix*U/200,th,n,m),a).second);
 }
 assert(f.eof()&&tables.size()>100000);
}
const Correction& corr(I x,I m,I th,int n){
 if(n>1)m=((m+U/20-1)/(U/20))*(U/20);
 auto it=tables.find({x,th,n,m});
 if(it==tables.end()){cerr<<x<<" "<<th<<" "<<n<<" "<<m<<endl;abort();}
 return it->second;
}
vector<pair<I,I>> classes;
I endpoint(I l,I h,I x,I B,int m){
 I lam=l-U,u=min(x,divd(bands[0].B,h));
 I d=U+x-Cf,s=up(x,pos(d));
 auto t=low(h,x,m*2,2);I cap=2*t.mean+s;
 auto pp=dist(t.v,t.mass,(8+4*(h/U+1))*m);
 auto v=low(h<=16*U?l:h,x,m*2,2);auto qq=h<=16*U?dist(v.v,v.mass,pp.size()-1):pp;
 assert(qq.size()==pp.size());
 for(int j=0;j<(int)pp.size();++j)pp[j]=(pp[j]+qq[j])/2;
 cap=v.mean+t.mean+s;
 I coeff=up(x,x);for(auto band:bands)if(l>=band.h)coeff+=divu(band.B,dn(l,l));
 I err=h<=16*U?(up(up(h-l,h-l),coeff)+11)/12:0;
 auto high=lowint(l,x,B);
 I a=high.q1;
 I wt[5]={expd(a)};
 I z=wt[0],upper=expu(a),prev=upper;for(int i=1;i<4;i++){wt[i]=dn(wt[i-1],a)/i;z+=wt[i];prev=(up(prev,a)+i-1)/i;upper+=prev;}wt[4]=pos(U-upper);z+=wt[4];
 I off=kval[(x*200+U-1)/U],off1=off-(Cf-C),dex=U+x-C;
 I basecredit=u>=U/m&&d>0?corr(x,0,0,0).gamma:0;
 I last=min(399*U/400,divd(U-dex-2,U-off));

 vector<V> many;
 const int nn=6;
 bool use_many=h<=10*U && x>=9*U/10 && u>=U/m;
 if(use_many){
    many.resize(nn+1);
    for(int n=2;n<=nn;n++)many[n].resize(n*2*m+1);
    auto split=[&](const Rate &r){
      V tmp(1,expd(r.mass));
      for(int n=1;n<=nn;n++){
         V b(n*2*m+1);
         for(int j=1;j<=2*m;++j)if(r.v[j]){
             for(int k=0;k<(int)tmp.size();++k)if(tmp[k])
               b[j+k]+=dn(r.v[j],tmp[k])/n;
         }
         if(n>=2)for(int j=1;j<=2*m*n;j++)many[n][j]+=b[j]/2;
         tmp=move(b);
      }
    };
    split(t);split(v);
 }
 for(int j=0;j<(int)pp.size();++j)if(pp[j]){
   I T=j*U/m;
   I save=0;
   for(int i=0;i<5;i++)if(wt[i]){
      I r=single(T,x,u,d,B,lam,i,x,false);
      if(!T&&r&&basecredit){
          if(basecredit>=d)r=0;
          else r=min(r,single(0,x,u,d-basecredit,B,lam,i,x));
      }
      if(!T&&r&&u>=U/m&&off1>0){
        for(I th:{U/2,3*U/4,9*U/10,99*U/100,last,last*9/10,last*7/8,last*3/4}){
          I dd=d-dn(th,off1);I x0=dn(x,U-th);
          if(dd<=0){r=0;break;}
          if(dd<=U-th-1)r=min(r,single(T,x,u,dd,B,lam,i,x0));
        }
      }
      if(!T&&r>U/100000 && u>=U/m && off1>0 && lam>=U/16 && i<2){
          I total=0;
          for(auto [E,pr]:classes){
             I cheap=d;
             for(I th:{0LL,last/2,last}){
                 I target=d-dn(th,off1)-(th?0:basecredit);I x0=dn(x,U-th);
                 if(target<=0){cheap=0;break;}
                 if(target>=U-th)continue;
                 cheap=min(cheap,single(0,x,u,target,B,lam,i,x0,false,E));
             }
             total+=up(pr,cheap);
             if(total>=r)break;
          }
          r=min(r,total+up(expu(classes.back().first),d));
      }
      if(!T && r && u>=U/m && d>0){
         const auto &a=corr(x,0,0,0);
         if(a.gamma>=d)r=0;
         else r=min(r,a.improve(single(0,x,u,d-a.gamma,B,lam,i,x),U));
      }
      
      if(use_many && i<=2 && r>U/100000 && j){
         for(int n=2;n<=nn;n++)if(j<int(many[n].size()) && dn(many[n][j],wt[i])>=100000){
            I slope=max(u,(T-n*(U/m))/n);
            I top=min(n*x,T+n*(U/m));
            I credit=corr(x,top,0,n).gamma;
            I updated=single(T,x,slope,d-credit,B,lam,i,x);
            cap-=dn(dn(wt[i],many[n][j]),pos(r-updated));
         }
      }
      save+=dn(wt[i],pos(T+s-r));
   }
   cap-=dn(save,pp[j]);
 }
 if(h<=8*U&&u<x&&u>=U/m&&x>=12*U/10){
   I el=expd(v.mass),eh=expd(t.mass);
   // All fraction decisions use the true cell before the auxiliary rounding.
   for(I bot=0;bot<x;bot+=U/m){
      I end=bot+U/m,top=min(x,end);
      auto weights=[&](I time,I prob){
        auto r=lowint(time,bot,top);
        return pair<I,I>{dn(prob,m*pos(dn(end,r.q1)-r.p2)),dn(prob,m*pos(r.p1-up(bot,r.q2)))};
      };
      auto [a,b]=weights(l,el);auto [c,e]=weights(h,eh);
      I p=(a+c)/2,q=(b+e)/2;if(!p&&!q)continue;
      assert(bot>0&&bot>=u-U/m);
      auto upper=[&](I time,I prob){
        auto r=lowint(time,bot,top);
        return pair<I,I>{up(prob,m*pos(up(end,r.q2)-r.p1)),up(prob,m*pos(r.p2-dn(bot,r.q1)))};
      };
      auto [a1,b1]=upper(l,expu(lowint(l,0,x).q1));
      auto [c1,e1]=upper(h,expu(lowint(h,0,x).q1));
      I ph=(a1+c1+1)/2,qh=(b1+e1+1)/2;
      assert(p<=ph&&q<=qh);
      I slope=max(u,bot);
      I credit=0;
      vector<pair<I,const Correction*>> alt;
      for(I th:{0LL,last/2,last*4/5,last}){
        if(th && off1<=0)continue;
        auto g=&corr(x,top,th,1);
        alt.emplace_back(th,g);
      }
      for(int i=0;i<5;i++)if(wt[i]){
         I raw1=single(bot,x,u,d,B,lam,i,x),raw2=single(end,x,u,d,B,lam,i,x);
         if(!raw1&&!raw2)continue;
         I raw=dn(p,raw1)+dn(q,raw2);
         I best=raw;
         for(auto [th,g]:alt){
           I target=d-dn(th,off1)-g->gamma;
           if(target>U-th)continue;
           I x0=dn(x,U-th);
           I m1=single(bot,x,slope,target,B,lam,i,x0);
           I m2=single(end,x,slope,target,B,lam,i,x0);
           best=min(best,g->improve(up(ph,m1)+up(qh,m2),ph+qh));
         }
         credit+=dn(wt[i],raw-best);
      }
      cap-=credit;
   }
 }
 assert(z<=U&&cap>=0);return cap+err;
}
int main(){
 read_credits();
 I E=0;
 for(int i=0;i<256;i++){
    I a=i<144?U/48:i<216?U/24:U/10;
    I pr=up(expu(E),U-expd(a));E+=a;
    classes.emplace_back(E,pr);
 }
 ifstream f("cloud.txt");
 ifstream in("prices.txt");
 for(I &p:kval){in>>p;p*=1000000;}assert(in);
 for(int i=1;i<=41;i++){
    int h,n;f>>h>>n;assert(h==(i<=32?2*i:2*(i-33)+3)&&n>0);
    dataH[h].resize(n);for(auto &p:dataH[h]){f>>p.p>>p.m>>p.q>>p.l;assert(f&&p.p>0&&p.m>0);}
 }
 int k;cin>>k;while(k--){Band b;cin>>b.l>>b.h>>b.B;bands.push_back(b);}
 I l,h,B;
 while(cin>>l>>h>>B){
    int F=h<=2*U?200:h<=8*U?100:50,m=h<=2*U?25:h<=4*U?20:h<=16*U?10:5;
    I total=0,last=0;
    for(I x=U/F;x<=B;x+=U/F){
       I q=endpoint(l,h,x,B,m);
       I e=(up(up(U/F,U/F),h+U)+11)/12;
       total+=up(U/F,min(q,(q+last+1)/2+e));last=q;
    }
    assert(B%(U/F)==0);
    cout<<l<<' '<<h<<' '<<B<<' '<<total<<'\n'<<flush;
 }
}
