#!/usr/bin/env python3
"""Rebuild every coefficient and every stage, or check the transcript alone."""
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import argparse,os,hashlib,sys
from tests import checks

root=Path(__file__).resolve().parent
os.chdir(root)
def check(b,s):
    if not b:raise ArithmeticError(s)
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def fullcheck(rowpath):
    rows=[]
    for idx,line in enumerate(rowpath.read_text().splitlines(),1):
        j,n,c,p,k=map(int,line.split())
        check(j==idx and min(n,c,p,k)>=0,'unexpected transcript row')
        if idx>1:check(all(a<=b for a,b in zip(rows[-1][2:],(c,p,k))),'non-monotone cumulative values')
        rows.append([j,n,c,p,k])
    check(len(rows)==36 and n==0 and p>=2**111,'coverage or stage count')
    print('Visits',k)
    print('Total charge numerator',c)
    print('Coverage numerator',p)
    x=Fraction(c,2**111)
    d=(x*10**15)//1+1
    print('V <= risk <= charge < %d.%015d'%divmod(d,10**15))
    return rows
def calculate(logs):
    checks()
    if logs:
        print('Checking stored stage totals only. No evaluation of the stopping rule.')
        fullcheck(Path('stages.txt'))
        return
    with TemporaryDirectory() as tempname:
        temp=Path(tempname)
        print('Regenerating conditional probabilities and price coefficients.',flush=True)
        with (temp/'input').open('wb') as fd:
            run([sys.executable,'-B','generate.py'],stdout=fd,check=True)
        check(sha(temp/'input')=='832237f9f10d6ab048b786130ebe244e93b07945aae34c24c3b6fcf0069685a1','unexpected coefficient stream')
        print('Compiling forward calculation.',flush=True)
        run([os.environ.get('CXX','g++'),'-std=c++20','-O3','-march=native','-ffp-contract=off','-fopenmp','run.cpp','-o',str(temp/'rule')],check=True)
        env=os.environ.copy()
        env.setdefault('OMP_NUM_THREADS','8')
        env.setdefault('MALLOC_ARENA_MAX','10')
        with (temp/'input').open('rb') as fd, (temp/'result').open('wb') as out:
            run([str(temp/'rule')],stdin=fd,stdout=out,check=True,env=env)
        obtained=fullcheck(temp/'result')
        recorded=[list(map(int,x.split())) for x in Path('stages.txt').read_text().splitlines()]
        check(obtained==recorded,'stage comparison failed')
        print('All 36 stage totals reproduced.')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--logs',action='store_true')
    calculate(parser.parse_args().logs)
