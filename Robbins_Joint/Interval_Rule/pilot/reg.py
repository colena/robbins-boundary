import numpy as np
D=np.fromfile("train",np.float32).reshape(-1,20)
def fit(data,plus=1):
 S=np.zeros((16,16));b0=0;projs=[]
 for d in np.array_split(data,40):
  v,x,z,m,l,h,b,H,p,a,r,end,it=d.astype(float).T[:13]
  y=x-2
  u=z-.06
  w=np.exp(-((v-1)/2.5)**2-.8*(v-1)-1.5*(u/.15)**2)
  L=np.maximum(l-1,0)
  R=np.maximum(3.4-h,0)
  F=np.array([1+y*0,y,y*y,np.maximum(y,0)**2,m/(m+1),L**2,R,y*R,L*y,u,u*y,1-1/v,(1-1/v)**2,p,a,r])
  S+=(F*w)@F.T
 ids=[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14][:plus]
 u=S[np.ix_(ids,ids)]
 b=S[ids,-1]
 coefs=np.linalg.solve(u+.3*np.eye(len(u)),b)
 print('mse', (S[-1,-1]-b@coefs)/S[0,0], [round(x,5) for x in coefs])
for i in [5,9,11,13,15]:fit(D,i)
