#ifdef NDEBUG
#error Assertions required
#endif
#include "basis.hpp"
const I C=2301729*1000000LL;V kval(381);
#include "records.h"
const I Cf=2302129*1000000LL;
struct law{I p,m,q=0,l=0;};
vector<law> dataH[65];
law cloud(int H,I a){
  const auto& t=dataH[H];
  if(a<=0)return {U,t[0].m-a};
  if(J(40)*a>=I(t.size()-1)*U)return t.back();
  int i=40*a/U;I b=40*a-i*U;
  return {t[i].p,up(t[i].m,U-b)+up(t[i+1].m,b)};
}
I single(I T,I x,I u,I d,I B,I lam,int k,I x0){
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
 if(!T&&lam<=3*U&&best>=U/100000){
    if(h<19)one(h+1);
    if(h>2&&h<=20)one(h-1);
 }
 return best;
}

I endpoint(I l,I h,I x,I B,int m){
 I lam=l-U,u=min(x,divd(bands[0].B,h));
 I d=U+x-Cf,s=up(x,pos(d));
 auto t=low(h,x,m*2,2);I cap=2*t.mean+s;
 auto pp=dist(t.v,t.mass,(8+4*(h/U+1))*m);
 auto v=low(h<=4*U?l:h,x,m*2,2);auto qq=h<=4*U?dist(v.v,v.mass,pp.size()-1):pp;
 assert(qq.size()==pp.size());
 for(int j=0;j<(int)pp.size();++j)pp[j]=(pp[j]+qq[j])/2;
 cap=v.mean+t.mean+s;
 I coeff=up(x,x);for(auto band:bands)if(l>=band.h)coeff+=divu(band.B,dn(l,l));
 I err=h<=4*U?(up(up(h-l,h-l),coeff)+11)/12:0;
 auto high=lowint(l,x,B);
 I a=high.q1;
 I wt[5]={expd(a)};
 I z=wt[0],upper=expu(a),prev=upper;for(int i=1;i<4;i++){wt[i]=dn(wt[i-1],a)/i;z+=wt[i];prev=(up(prev,a)+i-1)/i;upper+=prev;}wt[4]=pos(U-upper);z+=wt[4];
 I off=kval[(x*200+U-1)/U],off1=off-(Cf-C),dex=U+x-C;
 I last=min(399*U/400,divd(U-dex-2,U-off));
 for(int j=0;j<(int)pp.size();++j)if(pp[j]){
   I T=j*U/m;
   I save=0;
   for(int i=0;i<5;i++)if(wt[i]){
      I r=single(T,x,u,d,B,lam,i,x);
      if(!T&&r&&u>=U/m&&off1>0){
        for(I th:{U/2,3*U/4,9*U/10,99*U/100,last,last*9/10,last*7/8,last*3/4}){
          I dd=d-dn(th,off1);I x0=dn(x,U-th);
          if(dd<=0){r=0;break;}
          if(dd<=U-th-1)r=min(r,single(T,x,u,dd,B,lam,i,x0));
        }
      }
      save+=dn(wt[i],pos(T+s-r));
   }
   cap-=dn(save,pp[j]);
 }
 if(h<=4*U&&u<x&&u>=U/m&&x>=12*U/10){
   I el=expd(v.mass),eh=expd(t.mass);
   for(int j=1;j<(int)t.v.size();j++){
      I w=(dn(el,v.v[j])+dn(eh,t.v[j]))/2;
      if(!w)continue;
      I T=j*U/m;
      assert(T-U/m>=0);
      I slope=max(u,min(x,T-U/m));
      I top=min(x,T+U/m);
      I g=dual(top,1,x,dex,m,0,off,true).second;
      I credit=0;
      for(int i=0;i<5;i++)if(wt[i]){
         I raw=single(T,x,u,d,B,lam,i,x);
         I mod=single(T,x,slope,d-g,B,lam,i,x);
         credit+=dn(wt[i],pos(raw-mod));
      }
      cap-=dn(w,credit);
   }
 }
 assert(z<=U&&cap>=0);return cap+err;
}
int main(){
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
    int F=h<=2*U?100:50,m=h<=2*U?20:h<=8*U?10:5;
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
