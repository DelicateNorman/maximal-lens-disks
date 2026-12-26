"""Unroll sectors of the actual m=512, N=46 lens."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from direct import r,rho,L,N,m,patches,lift,residual,mass,poles,root

fig,axes=plt.subplots(1,2,figsize=(12,4.9),gridspec_kw={'width_ratios':[1.7,1]})
fig.subplots_adjust(left=.075,bottom=.17,top=.73,right=.975,wspace=.28)
dark='#15364D'
green='#007E76'
rust='#AC461E'
fig.text(.045,.89,'Positive images between staggered rings',size=18,color=dark,weight='bold')
fig.text(.045,.80,'A sector of a 23,553-mass lens. Every shaded box traps one positive image for the entire certified source disk.',size=11,color=dark)
for ax,lo,hi in zip(axes,[-1.7,(N-1)*L-1.9],[2*L+2,N*L+1.7]):
    ax.set_facecolor('#F2F6F6')
    ax.set_xlim(lo,hi)
    ax.set_ylim(-.52,1.52)
    ax.set_yticks([0,.5,1,1.5])
    ax.set_xlabel('Scaled log radius from inner edge',size=11,labelpad=7,color=dark)
    ax.tick_params(labelcolor=dark,length=0)
    ax.grid(color='white')
    ax.set_axisbelow(True)
    for edge in ax.spines.values():edge.set_visible(False)
    for i in range(N+1):
        ax.scatter((i-.5)*L,i%2,marker='*',s=142,color=rust,zorder=4)
        if not lo<i*L<hi:continue
        for a,b,h,c in patches(i):
            j=-int(i%2==1 and c>0)
            y=c/np.pi+i%2+2*j
            ax.add_patch(Rectangle((i*L+a,y-h/np.pi),b-a,2*h/np.pi,fc='#B8E4DC',ec=green,lw=1.2))
            def val(pair):
                z=lift(i,*pair,j)
                f=residual(z,.07/m*np.exp(.5j))
                return [f.real,f.imag]
            s=root(val,[(a+b)/2,c],tol=1e-10)
            t,theta=s.x
            assert a<t<b and abs(theta-c)<h and np.linalg.norm(val(s.x))<1e-10
            ax.scatter(i*L+t,y+(theta-c)/np.pi,color=dark,s=36,zorder=4)
axes[0].set_ylabel('Scaled angle / π',size=11,labelpad=6,color=dark)
axes[0].text(.04,.9,'Inner edge and two interior gaps',transform=axes[0].transAxes,color=dark,weight='bold')
axes[1].text(.04,.9,'Last gap and outer edge',transform=axes[1].transAxes,color=dark,weight='bold')
axes[0].scatter([],[],marker='*',s=110,color=rust,label='Point mass')
axes[0].scatter([],[],s=29,color=dark,label='Positive image for one source')
axes[0].legend(loc='lower left',ncol=2,frameon=False,labelcolor=dark)
fig.savefig('rings.png',dpi=185)
