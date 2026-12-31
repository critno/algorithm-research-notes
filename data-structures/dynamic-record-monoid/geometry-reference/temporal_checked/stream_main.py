"""Read temporal Q/U events one line at a time and flush each query answer."""
from fractions import Fraction
import sys

from fast_online import Online


def number(token):
    try:
        return int(token)
    except ValueError:
        return Fraction(token)


def main(stdin=sys.stdin,stdout=sys.stdout):
    header=stdin.readline().split()
    if len(header) not in (1,2):
        raise ValueError("first line must be n or n q")
    n=int(header[0]); limit=int(header[1]) if len(header)==2 else None
    if n<1 or (limit is not None and limit<0):
        raise ValueError("array length must be positive and event count nonnegative")
    values=[]
    while len(values)<n:
        line=stdin.readline()
        if not line: raise ValueError("input ended inside the initial array")
        values.extend(number(x) for x in line.split())
    if len(values)!=n: raise ValueError("the final array line has extra values")
    structure=Online(values); remaining=limit
    try:
        while remaining is None or remaining>0:
            line=stdin.readline()
            if not line:
                if limit is not None: raise ValueError("input ended before q events")
                break
            args=line.split()
            if not args: continue
            if len(args)!=3: raise ValueError("expected U p value or Q l r")
            kind,x,y=args
            if kind.upper()=="U":
                structure.assign(int(x),number(y))
            elif kind.upper()=="Q":
                print(structure.query(int(x),int(y)),file=stdout,flush=True)
            else:
                raise ValueError("unknown operation")
            if remaining is not None: remaining-=1
    finally:
        structure.close()


if __name__=='__main__':
    main()
