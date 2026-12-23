// Upper bound on the chance that a positive insertion can reach the hinge.
// All upper jumps are <=cap, with integral per unit intensity <=lag.
I chance(I l,I h,I B,I y,I intercept,I slope,I cap,I lag,I mean){
  I result=U;
  for(I t:{1,2,3,4,5,7,10,13,17,21,28,35}){
    if(t*cap>6*U)continue;
    I s=0,w=t*U;
    for(I j=1;j<=34;j++){
      s+=w;w=(up(w,t*cap)+j)/(j+1);
    }
    s+=2*w;
    I neg=dn(U-expu(t*dn(slope,B)),divd(mean,B)+dn(l-U,y-B));
    I loss=neg-t*(intercept+cap)-up(up(h-U,lag),s);
    if(loss>0)result=min(result,expu(loss));
  }
  return result;
}
