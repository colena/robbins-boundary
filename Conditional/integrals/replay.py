"""Compare the supplied panel prices with fresh kernel evaluations."""
import os
from concurrent.futures import ThreadPoolExecutor
from subprocess import check_output
from sys import argv
from check import read, root, bands, U

prefix = '5\n'+''.join(f'{int(l*U)} {int(h*U)} {int(b*U)}\n'
                      for (l,b),(h,_) in zip(bands,bands[1:]))

def arguments(binary, name, i, row):
    key = row[:3]
    if binary in ('early','time','run'):
        return key
    f = 100 if i<256 else 80 if i<512 else 50
    if binary in ('option','six','wide','veto'):
        return key+[f]
    m = 75 if i<512 else 60 if i<832 else 30
    if binary=='high':
        return key+[m,f,row[3]]
    if name=='basic':
        ax = 2 if i<512 else 1
    else:
        m = 120 if i<512 else 75 if i<832 else 48
        ax = 2 if i<160 else 1 if i<(512 if name=='tree' else 384) else 0
    return key+[m,f,ax,16]

def replay(group,binary,name,sample):
    rows = read(group+'/'+name+'.txt')
    def batch(indices):
        data = prefix+''.join(' '.join(map(str,arguments(binary,name,i,rows[i])))+'\n'
                             for i in indices)
        raw = check_output([root/'build'/binary],cwd=root/group,text=True,input=data)
        actual = [list(map(int,x.split())) for x in raw.splitlines()]
        expected = [rows[i] for i in indices]
        assert actual==expected,(binary,name,indices,actual[:2],expected[:2])
    if sample:
        batch([72])
    else:
        with ThreadPoolExecutor(int(os.getenv('JOBS','2'))) as pool:
            list(pool.map(batch,[range(i,min(i+8,len(rows))) for i in range(0,len(rows),8)]))
    print(group,name,'match',1 if sample else len(rows),flush=True)

if __name__=='__main__':
    assert len(argv)==2 and argv[1] in ['sample','panels']
    for group,tasks in [('accept',[('run','rows'),('early','early'),('time','time')]),
                        ('reject',[('high','sharper'),('solver','basic'),('solver','refined'),
                                   ('extra','tree'),('option','credits'),('six','six'),('wide','wide')]),
                        ('arrival',[('veto','rows')])]:
        for binary,name in tasks:
            replay(group,binary,name,argv[1]=='sample')
