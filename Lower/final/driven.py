from early import U, bands, surv, F, Path, run, check_output
import sys
from bisect import bisect_left
root=Path('../reference') if len(sys.argv)==1 else Path(sys.argv[1])
files=[root/k/'guide.dat' for k in ['pilot','full']]
guides=[sorted([list(map(F,line.split())) for line in fn.read_text().splitlines()]) for fn in files]
vs=[a[0] for a in guides[0]]
assert len(vs)==640 and all(len(a)==42 for g in guides for a in g)
assert vs==[a[0] for a in guides[1]]
def coeff(guide,v,z):
    i=bisect_left(vs,v)
    if i>0 and v-vs[i-1]<=vs[i]-v:i-=1
    j=round((z-F('1.35'))/F('.04'))
    return guide[i][j+1]
def primary(u,n,m,f):
    data='5\n'+''.join(f'{int(l*U)} {int(h*U)} {b*U//100}\n' for (l,b),(h,_) in zip(bands,bands[1:]))
    for k in range(n):
        l=F(u*(n+k),n);h=l+F(u,n)
        assert l*U%1==h*U%1==0 and all(not l<a<h for a,_ in bands)
        b=[b for a,b in bands if a<=l][-1]
        data+=f'{int(l*U)} {int(h*U)} {b*U//100} {m} {f}'
        if h<=F(5,2):
            v=(l+h)/2
            for x,y in [(F(b,100),F(2)),(F(2),F('2.5'))]:
                while x<y:
                    z=min(x+F(1,f),y)
                    for guide in [*guides,None]:
                        d=coeff(guide,v,z) if guide else F(0)
                        T=F('-.148')+F('.536')/v-F('.383')*d+F('1.116')*(z-2)*(1/v-F('.65'))
                        data+=' '+str(max(1,min(420,round(1000*T))))
                    x=z
        data+='\n'
    return check_output(['./driven'],input=data,text=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    run(['g++','-std=c++17','-O3','-ftrapv','driven.cpp','-o','driven'],check=True)
    with open('driven.txt','w') as fout:
       for params in [(1,256,75,100),(2,256,75,80),(4,320,60,50),(8,400,30,50)]:
          rows=primary(*params)
          fout.write(rows);fout.flush()
          tot=[0]*5
          n=0
          for s in rows.splitlines():
              l,h,b,*loss=[F(int(w),U) for w in s.split()]
              t=F(surv(l)-surv(h)+1,U)/b
              for k,c in enumerate(loss):tot[k]+=c*t
              n+=int(loss[0]>loss[-1])
          print('band',params[0],n,'control, zero, pilot, full, joint',*map(float,tot),'difference',float(tot[0]-tot[-1]),flush=True)
