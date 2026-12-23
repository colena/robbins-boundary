from pathlib import Path
import subprocess as sp,os,sys
from concurrent.futures import ThreadPoolExecutor
def work(k):
 s=sp.check_output(['../build/records',str(k),'500'],text=True)
 print(k, len(s.splitlines()),flush=True)
 return s
with ThreadPoolExecutor(int(os.getenv('JOBS',2))) as p:
 text=''.join(p.map(work,[k for k in range(180,373) if k not in [369,371]]))
assert Path('credits.txt').read_text()==text
