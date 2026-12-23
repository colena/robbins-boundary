// Uses the directed Poisson recurrences of the accompanying lower calculation.
#define main other_main
#include "main.cpp"
#undef main
// At a fixed lower reciprocal time l, round the compensated jumps in convex order.
// C is an upper bound on the NONCOMPENSATED total mean of Z(B), in units 10^-12.
I loss2(I l,I B,int m,I C) {
 assert(l>=2*U && l<=128*U && B<=2*U && m<=300);
 V minus(m+1),plus(m+1);
 I nsum=0,psum=0,off=0;
 for(int j=1;j<=m;j++){
   I low=(3*U*(2*j-1)+2*m-1)/(2*m);
   I high=3*U*(2*j+1)/(2*m);
   if(3*U*(2*j+1)>B*(2*m))break;
   if(3*U*(2*j+3)>B*(2*m))high=B;
   minus[j]=lowint(l,low,high).q1;
   nsum+=minus[j];off+=j*minus[j];
 }
 // a_j=(j-.5+1/(4j))/m. For fixed t=K(p), the scaled
 // density t^(3/2)|dp/dt| is nondecreasing. Thus the conditional
 // mean in [a_j,a_(j+1)] is at least sqrt(a_j a_(j+1)) >= j/m.
 auto aj=[&](int j){return pair<I,I>{4LL*j*j-2*j+1,4LL*j*m};};
 auto pk=[&](int j){ // floor inverse K(a_j)
   auto [a,b]=aj(j);
   if(a*3>=b)return (3*U*(b-a))/b;
   I t=root((4*U*b)/(3*a));
   while(J(t+1)*(t+1)*3*a<=J(4)*U*U*b)++t;
   assert(J(t)*t*3*a<=J(4)*U*U*b);
   return t;
 };
 for(int j=1;j<m;j++){
    auto [a,b]=aj(j+1);
    if(3*a*U>(3*U-B)*b)break;
    auto [a2,b2]=aj(j+2);
    I low=3*a2*U>(3*U-B)*b2 ? B:pk(j+1)+1;
    I high=pk(j);assert(high>low&&low>=B);
    plus[j]=dn(l-U,high-low);psum+=plus[j];off-=j*plus[j];
 }
 // Mean compensation uses these thinned rates exactly. Truncate the two
 // nonnegative probability sequences at arbitrary indices.
 int N=min(49500,int(m*(1.05*(l/double(U))+6*sqrt(l/double(U))+10)));
 V n=dist(minus,nsum,N),p=dist(plus,psum,N);
 const I S=1000000;
 I bias=m*C+off;
 I b=bias/(U/S)+(bias%(U/S)>0);
 assert(abs(b)<30000000000LL);
 I j=0;J m0=0,m1=0,m2=0,tot=0;
 for(I i=0;i<=N;i++){
    I z=i*S-b;
    if(z<=0)continue;
    while(j<=N&&j*S<z){
        m0+=p[j];m1+=J(p[j])*(j*S);m2+=J(p[j])*(j*S)*(j*S);j++;
    }
    J q=m0*z*z-2*m1*z+m2;assert(q>=0);
    tot+=q/(J(S)*S*m*m)*n[i];
 }
 return I(tot/U);
}
int main(){
 int k;cin>>k;
 while(k--){Band z;cin>>z.l>>z.h>>z.B;bands.push_back(z);}
 I l,B,c;int m;
 while(cin>>l>>B>>m>>c) cout<<loss2(l,B,m,c)<<'\n';
}
