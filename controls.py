"""Negative controls for the source-disk checker."""
from pathlib import Path
import json
from verify import check

rows=json.loads(Path('certificates.json').read_text())
tests=[]
for d in rows:
    tests.extend([dict(d,radius=[1,4]),dict(d,M=30),dict(d,L=[6,1]),dict(d,slack=[1,5])])
d=rows[-1]
for k,v in [('M',True),('M',0),('W',[3,1]),('W',[1,2]),('fraction',[1,1]),
            ('radius',[1,0]),('radius',[0,1]),('L',[True,2]),('edge',[]),
            ('edge',[[0,1],[1,1],[1,1]]),('interior',[[0,1],[1,1],[1,1]]),
            ('interior',[[1,2],[3,2],[2,1]]),('extra',1)]:
    tests.append(dict(d,**{k:v}))
for t in tests:
    try:check(t,False)
    except ValueError:continue
    raise ArithmeticError('insufficient witness passed')
print(len(tests),'invalid or insufficient records rejected')

for row,cap in zip(rows,(14592,14235,14884,14801,14945),strict=True):
    faces,total=check(row,False)
    if not all(v*100000>b for v,b in zip(faces,(15321,17712,15138,25003,20468,28350),strict=True)):raise ArithmeticError("face bound")
    if not total*100000<cap:raise ArithmeticError("total bound")
print('printed bounds in both tables checked')
