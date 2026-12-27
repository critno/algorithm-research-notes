"""Run all finite checks. Requires CPython 3.10+ and no packages."""
import argparse
from pathlib import Path
import subprocess
import sys

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--seed',type=int,help='override every script seed')
    arg=p.parse_args()
    if not __debug__:
        p.error('Do not disable assertions.')
    base=Path(__file__).resolve().parent
    for file in ('check_pivot.py','check_height.py','check_sweep.py','check_cells.py','check_separation.py'):
        print('==',file,'==',flush=True)
        args=[sys.executable,'-B',str(base/file)]
        if arg.seed is not None and file!='check_separation.py': args+=['--seed',str(arg.seed)]
        subprocess.run(args,cwd=base,check=True)
    print('All finite checks passed.',flush=True)

if __name__=='__main__': main()
