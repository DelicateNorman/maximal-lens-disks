"""Alternative numerical audit by series without the closed-form face formulas."""
import mpmath as m
import json
from pathlib import Path
from verify import check

m.mp.dps=100
def rat(pair):return m.mpf(pair[0])/pair[1]
def need(ok):
    if not ok:raise ArithmeticError('series check failed')

def alternate(row):
    L,W,F,C=[rat(row[k]) for k in ('L','W','fraction','radius')]
    M=row['M']
    targets,total=check(row,False)
    v=[]
    for edge,key in enumerate(('interior','edge')):
        l,r,h=map(rat,row[key])
        def D(t,y):
            w=t+1j*(y+(m.pi if edge else 0))
            return t-L*m.fsum(m.exp(-j*(L/2+w))-
                (0 if edge else (-1)**j*m.exp(-j*(L/2-w))) for j in range(1,200))
        v.extend([-D(l,0 if edge else h).real,D(r,h if edge else 0).real,-D(r if edge else l,h).imag])
    def compare(value,ball):
        mid=m.mpf(ball.mid().str(42,radius=False))
        need(abs(mid-value)<m.mpf('1e-39'))
    for x,y in zip(v,targets):compare(x,y)
    # Expand both geometric factors for the omitted ring sum.
    d=m.exp(-3*L/2+W)
    outer=m.fsum(m.exp(-k*L)*(1+m.exp((4+2*k)*L/M)) for k in range(60))
    far=L*outer*m.fsum(d**k for k in range(1,60))
    near=L*m.expm1(2*L/M)*m.fsum(m.exp(-k*L/2)*(m.exp(k*W)+1) for k in range(1,160))
    radius=m.exp(L*F+W/M)*C/2
    compare(far+near+radius+W**2*m.exp(2*W/M)/M,total)

rows=json.loads(Path('certificates.json').read_text())
for row in rows:alternate(row)
print('series and 160-bit midpoints agree within 1e-39 on',len(rows),'records')
