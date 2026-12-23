#define main original_main
#include "main.cpp"
#undef main
// For each time x height cell compare the old step and a duration from the enriched source.
// All actions are fixed for an entire rectangle before either chord is taken.
array<I,5> comparecell(I l,I h,I B,int m,int F){
 assert(h<=16*U&&l>=U&&m<=75&&U%F==0);
 I rho=divu(h,l),wt=up(up(rho,rho),rho),excess=(wt-U+7)/8;
 I den=dn(l,l);
 I cc=0;for(auto band:bands)if(h>band.l)
   cc+=divu(band.B,2*den);
 auto chord=[&](I low,I high,I mixed){
  I a=low+high; I val=(a+int(a>0))/2;
  val+=up(excess,pos(low-high));
  return val+(up(up(h-l,h-l),cc+mixed)+5)/6;
 };
 I base=0,tuned=0,full=0,both=0,plain=0;
 for(int k=0;k<2;k++){
  bool neg=!k;I x=k?2*U:B,end=k?4*U:2*U;
  auto rc=[&](I x){return chord(latept(l,l,B,x,m,neg),latept(h,h,B,x,m,neg),2*U);};
  I y=rc(x);
  while(x<end){
    I z=min(end,x+U/F);
    I w=rc(z);
    I aw=y+w,tg=aw,ft=aw,ab=aw;
    if(z<=5*U/2){
      auto alt=[&](I T){
        T=max(T, U-divd(2*U,z));
        Step g(z,T);
        I u=chord(steppt(l,l,B,x,g,m,neg),steppt(h,h,B,x,g,m,neg),up(x,g.Lag(x)));
        I v=chord(steppt(l,l,B,z,g,m,neg),steppt(h,h,B,z,g,m,neg),up(z,g.Lag(z)));
        return u+v;
      };
      I T=h<=5*U/4?U/4:h<=3*U/2?U/5:h<=2*U?3*U/20:h<=3*U?U/20:U/40;
      aw=min(aw,alt(T)); tg=ft=ab=aw;
      if(h<=5*U/2){
       I q,r,s;cin>>q>>r>>s;assert(cin&&s>0&&s<=420&&q>0&&q<=420&&r>0&&r<=420);
       if(max(T,U-divd(2*U,z))!=max(q*(U/1000),U-divd(2*U,z))) tg=min(tg,alt(q*(U/1000)));
       if(max(T,U-divd(2*U,z))!=max(s*(U/1000),U-divd(2*U,z))) ab=min(ab,alt(s*(U/1000)));
       if(r==q)ft=tg;
       else if(max(T,U-divd(2*U,z))!=max(r*(U/1000),U-divd(2*U,z))) ft=min(ft,alt(r*(U/1000)));
      }
    }
    auto part=[&](I a){return a<0?-dn(z-x,-a)/2:(up(z-x,a)+1)/2;};
    base+=part(aw);plain+=part(ab);tuned+=part(tg);full+=part(ft);both+=part(min(tg,ft));
    y=w;x=z;
  }
 }
 return {base,plain,tuned,full,both};
}
int main(){
 int k;cin>>k;while(k--){Band z;cin>>z.l>>z.h>>z.B;bands.push_back(z);}
 I l,h,b;int m,F;
 while(cin>>l>>h>>b>>m>>F){
   auto [u,d,v,f,t]=comparecell(l,h,b,m,F);
   assert(u>=d&&d>=0&&u>=v&&u>=f&&min(f,v)>=t&&t>=0);
   cout<<l<<' '<<h<<' '<<b<<' '<<u<<' '<<d<<' '<<v<<' '<<f<<' '<<t<<'\n';
 }
}
