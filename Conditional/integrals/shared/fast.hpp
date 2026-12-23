#pragma once
// Lower Panjer recurrence with one dyadic scale per prefix.
// Use after including the preceding fixed-point and Ball definitions.
V fast_dist(const V &rates, I mass,int n){
 assert(0<=mass&&mass<5000*U&&0<n&&n<=50000);
 assert(rates.size()<=601);
 Ball z=normal((DB(1)<<63)-(DB(mass)*(1LL<<27)+U-1)/U,-63);
 for(int i=0;i<36;++i)z=normal(DB(z.m)*z.m,z.e*2);
 vector<pair<int,UInt>> w;I tot=0;DB sum=0;
 for(int i=1;i<(int)rates.size();++i)if(rates[i]){
   assert(0<rates[i]&&rates[i]<=mass);
   tot+=rates[i];sum+=DB(i)*UInt(rates[i]);
   w.push_back({i,UInt(rates[i])*i});
 }
 assert(tot<=mass&&sum<(DB(1)<<64));
 vector<UInt>a(n+1);V v(n+1);a[0]=z.m;int scale=-z.e;I vv=0;
 for(int j=0;j<=n;++j){
   if(j){
     DB q=0;
     for(auto [i,b]:w){if(i>j)break;q+=DB(a[j-i])*b;}
     DB x=q/(UInt(U)*j);
     if(x>>64){
       int shift=digits(x)-57;assert(0<shift&&shift<64&&scale>=shift);
       for(int l=0;l<j;++l)a[l]>>=shift;
       scale-=shift;x>>=shift;
     }
     a[j]=UInt(x);
   }
   assert(scale>=0);
   if(scale<128)v[j]=I((DB(a[j])*U)>>scale);
   vv+=v[j]; if(vv>=U-15000){v.resize(j+1);break;}
 }
 assert(vv<=U);return v;
}
