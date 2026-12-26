"""A second construction, using separate error bounds on strips of each face."""
from flint import arb as A,ctx
from verify import margins,need

ctx.prec=180
def test(numer=188):
    L=A(534)/100
    M=10**6
    F=A(1)/11
    C=A(numer)/1000
    q=(-L/2).exp()
    def error(x):
        a=q*x.exp()
        b=q*(-x).exp()
        E1=x*x/M*(2*x/M).exp()
        E2=L*((2*L/M).exp()-1)*(a/(1-a)+b/(1-b))
        E3=L*(q**2)*(a+b)/(1-q**2*a)*(4*L/M).exp()/(1-(-L+2*L/M).exp())
        return E1+E2+E3+C/2*(L*F+x/M).exp()
    results=[]
    for edge,(l,r,h) in enumerate([(467,1692,681),(-1500,0,1000)]):
        l,r,h=(A(x)/1000 for x in [l,r,h])
        need(-L/2<l<r<L/2 and 0<h<A.pi()/2)
        left,right,_=margins(L,l,r,h,edge)
        results.extend([left-error(abs(l)),right-error(abs(r))])
        for j in range(8):
            t=l+(r-l)*j/8
            u=l+(r-l)*(j+1)/8
            z=margins(L,t,u,h,edge)[2]
            results.append(z-error(abs(t).max(abs(u))))
    need(all(v>A(1)/10000 for v in results))
    return results

if __name__=='__main__':
    print('20 strict margins, minimum',min(test()).str(11))
    for c in (189,190,200):
        try:test(c)
        except ValueError:continue
        raise ArithmeticError('larger claim accepted')
    print('three larger strip claims rejected')
