"""Diagnostic using all 23553 individual lenses in physical coordinates."""
import numpy as np
from scipy.optimize import root

m=512
N=46
L=5.4
r=np.exp((np.arange(N+1)-N)*L/m)
rho=np.sqrt(r[:-1]*r[1:])
angles=(2*np.pi*np.arange(m)[None,:]+np.pi*(np.arange(1,N+1)[:,None]%2))/m
poles=np.r_[0.,(rho[:,None]*np.exp(1j*angles)).ravel()]
mass=np.r_[r[0]**2,np.repeat(np.diff(r**2)/m,m)]
def need(v):
    if not v:raise ArithmeticError('direct test failed')
need(len(poles)==23553 and abs(mass.sum()-1)<1e-14 and mass.min()>0)

def residual(z,u):
    return z-np.conj(np.sum(mass/(z-poles)))-u

def grouped(z):
    k=np.arange(1,N+1)
    return r[0]**2+np.sum(np.diff(r**2)/(1-(-1.)**k*(rho/z)**m))

def patches(i):
    if i in (0,N):
        return [(-1.5,0,1,np.pi)] if i==N else [(0,1.5,1,0)]
    return [(.43,1.6,.73,0),(-1.6,-.43,.73,np.pi)]

def lift(i,t,y,j):
    return r[i]*np.exp((t+1j*(y+(i%2)*np.pi+2*np.pi*j))/m)

if __name__=='__main__':
    smallest=1
    solves=0
    tests=0
    mismatch=0
    for i in range(N+1):
        for a,b,h,c in patches(i):
            for j,phase in [(0,0),(m//5,1.54),(m-1,3.9)]:
                u=.07/m*np.exp(1j*phase)
                def value(t,y):
                    z=lift(i,t,y,j)
                    f=z*np.conj(residual(z,u))*m/(2*r[i]**2)
                    return np.array([f.real,-f.imag])
                s=root(lambda v:value(*v),[(a+b)/2,c],tol=1e-10)
                t,y=s.x
                need(a<t<b and abs(y-c)<h and np.linalg.norm(value(t,y))<1e-8)
                z=lift(i,t,y,j)
                mismatch=max(mismatch,abs(grouped(z)-np.sum(mass*z/(z-poles))))
                det=1-abs(np.sum(mass/(z-poles)**2))**2
                need(det>0)
                smallest=min(smallest,det)
                solves+=1
                for f in [0,.5,1]:
                    y=c+h*(2*f-1)
                    t=a+f*(b-a)
                    need(value(a,y)[0]<0<value(b,y)[0])
                    need(value(t,c-h)[1]<0<value(t,c+h)[1])
                    tests+=4
    need(mismatch<1e-12)
    print(len(mass),'physical masses,',solves,'positive images,',tests,'face tests')
    print('minimum sampled determinant above',np.floor(smallest*100)/100)
    print('maximum ring identity mismatch below 1e-12')
