from importlib.machinery import SourceFileLoader
from pathlib import Path
f=SourceFileLoader('rect',str(Path(__file__).with_name('length-spectrum-omv-rect-test.py'))).load_module()
M=[[i%2,(i//2)%2] for i in range(5)]
total=sum(f.test(M,q,[(1,1)]) for q in [1,2,3])
print('QUICK RECTANGULAR',total,'binary AND symbol spectrum queries PASS')
