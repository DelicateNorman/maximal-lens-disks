"""Uniform source radii for staggered polygonal gravitational lenses."""
from pathlib import Path
from flint import arb as A,ctx
import json,sys

def need(condition):
    if not condition: raise ValueError('invalid or inconclusive enclosure')

def num(value):
    need(type(value) is list and len(value)==2)
    p,q=value
    need(type(p) is int and type(q) is int and q>0)
    return A(p)/q

def margins(L,left,right,angle,edge):
    q=(-L/2).exp()
    c,s=angle.cos(),angle.sin()
    def face(t,C):
        a=q*(-t).exp()
        b=q*t.exp()
        if edge:
            return t+L*(a*C+a*a)/(1+2*a*C+a*a)
        return t-L*((a*C-a*a)/(1-2*a*C+a*a)+(b*C+b*b)/(1+2*b*C+b*b))
    a=q*(-right).exp()
    if edge:
        return [-face(left,1),face(right,c),L*s*a/(1+2*a*c+a*a)]
    a=q*(-left).exp()
    b=q*left.exp()
    return [-face(left,c),face(right,1),L*s*(b/(1+2*b*c+b*b)-a/(1-2*a*c+a*a))]

def check(data,verbose=True):
    ctx.prec=160
    need(type(data) is dict and set(data)=={'L','W','M','fraction','interior','edge','radius','slack'})
    M=data['M']
    need(type(M) is int and M>=3)
    L,W,F,C,S=[num(data[key]) for key in ('L','W','fraction','radius','slack')]
    need(0<2*W<L and F>0 and C>0 and S>0)
    rows=[]
    for edge,key in enumerate(('interior','edge')):
        seq=data[key]
        need(type(seq) is list and len(seq)==3)
        l,r,h=map(num,seq)
        need(-W<=l<r<=W and 0<h<A.pi()/2)
        if not edge:need(l>0)
        rows.extend(margins(L,l,r,h,edge))
    # Cauchy bounds for the neglected rational terms, uniform in the ring index.
    q=(-L/2).exp()
    a=(-L/2+W).exp()
    d=(-3*L/2+W).exp()
    E1=W*W/M*(2*W/M).exp()
    E2=L*((2*L/M).exp()-1)*(a/(1-a)+q/(1-q))
    E3=L*d/(1-d)*(1/(1-(-L).exp())+(4*L/M).exp()/(1-(-L+2*L/M).exp()))
    source=C/2*(L*F+W/M).exp()
    total=source+E1+E2+E3
    need(all(v>S>total for v in rows))
    if verbose:
        print('m >=',M,'N/m <=',F.str(8),'m radius >=',C.str(8))
        print('faces',*(v.str(10) for v in rows))
        print('errors and source',*(v.str(10) for v in (E1,E2,E3,source)))
        print('total',total.str(10),'below',S.str(8))
    return rows,total

if __name__=='__main__':
    data=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'certificates.json').read_text())
    need(type(data) is list and data)
    for row in data:check(row)
