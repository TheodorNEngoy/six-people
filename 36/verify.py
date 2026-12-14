"""Compile and run the two global verifiers, local enumeration and witness check.
No downloads. The build and both runs take place in a temporary directory.
Use --first for just the main proof, or --witness for the small Python check.
"""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import argparse
import os
import shlex
import shutil
import subprocess
import sys

root=Path(__file__).resolve().parent
sums='a1e8c0df30e5ac008b139256aa5867e55400a7bc79c8a726531baf2ebdb0404d'
expected='-385572756813621449280'


def require(ok,m):
    if not ok:
        raise RuntimeError(m)


def manifest():
    f=root/'SHA256SUMS'
    if not f.exists():
        return
    for line in f.read_text().splitlines():
        code,name=line.split('  ',1)
        p=(root/name).resolve(strict=True)
        p.relative_to(root)
        require(sha256(p.read_bytes()).hexdigest()==code,name)
    print('All recorded hashes match.',flush=True)


def build(directory,name,lang):
    is_c=lang=='c11'
    cmd=shlex.split(os.getenv('CC','cc') if is_c else os.getenv('CXX','c++'))
    suffix='.c' if is_c else '.cpp'
    cmd+=['-std='+lang,'-O3','-Wall','-Wextra','-ftrapv',name+suffix,'-o',name]
    subprocess.run(cmd,cwd=directory,check=True)


def run(d,title,signatures):
    cmd=[sys.executable,'-IBu',title+'.py']
    p=subprocess.run(cmd,cwd=d,check=True,stdout=subprocess.PIPE,text=True)
    print(p.stdout,end='',flush=True)
    for text in signatures:
        require(text in p.stdout,title+' failed to reproduce '+text)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--witness',action='store_true')
    group.add_argument('--first',action='store_true')
    args=parser.parse_args()
    manifest()
    with TemporaryDirectory() as tmp:
        d=Path(tmp)
        for s in 'graph36.json check.py profiles.h enumerate.c nine.cpp direct.cpp direct.py literal.py'.split():
            shutil.copyfile(root/s,d/s)
        if not args.first:
            run(d,'literal',['PASS.',expected])
        if not args.witness:
            build(d,'enumerate','c11')
            build(d,'nine','c++17')
            run(d,'check',[sums,'Local check passed.',expected,'PASS.'])
            if not args.first:
                build(d,'direct','c++17')
                run(d,'direct',[sums,expected,'PASS.'])
    print('Requested calculations passed. Independent mathematical review is still needed.')
