from readout import *
import matplotlib.pyplot as plt
plt.rcParams.update({'text.color':'#ecf2f4','axes.labelcolor':'#c6d6de','xtick.color':'#b0c1ce','ytick.color':'#b0c1ce','font.size':11})
fig,ax=plt.subplots(2,2,figsize=(13,7.6),facecolor='#091724')
fig.subplots_adjust(top=.80,bottom=.13,left=.075,right=.965,hspace=.58,wspace=.25)
fig.text(.065,.935,'CLOCKFIELD   /   03      •      NONLINEAR RESPONSE',color='#6cdac2',weight='bold')
fig.text(.062,.865,'The signal that survives cancellation is slow',size=23,weight='bold')
teal,amber,extra='#64e1c4','#ffbf65','#adb5ff'
for a,title in zip(ax.ravel(),['One pulse at the receiver','Single-pulse spectrum','Both pulses together','Effect of an earlier pulse on a weak probe']):
    a.set_facecolor('#091724')
    a.set_title(title,loc='left',pad=10,weight='bold')
    for s in a.spines.values():s.set_visible(False)
    a.grid(color='#233744',lw=.8)
t,p=get(d=1)
for x,c,l in [(p.imag,teal,'Imaginary'),(p.real,amber,'Real')]:
    ax[0,0].plot(t,x,color=c,label=l)
    f,b=spec(t,x)
    q=f<=110
    ax[0,1].plot(f[q],100*b[q]/b.sum(),'o-',ms=4,color=c,label=l)
for k,txt in ((36,'K'),(72,'2K')):
    ax[0,1].axvline(k,color='white',alpha=.4,ls=':')
    ax[0,1].text(k+2,61,txt)
ax[0,1].set(xlabel='Angular frequency',ylabel='Share per bin (%)')
ax[0,0].set(xlabel='Simulation time s',ylabel='Displacement / ε')
ax[0,0].legend(frameon=False,loc='upper left',fontsize=9)
a=ax[1,0]
for e,c in [(.005,amber),(.0001,teal)]:
    t,v=get(e=e)
    a.plot(t,v.real,color=c,label=f'ε = {e}')
a.legend(frameon=False,loc='upper left',fontsize=9)
a.set(xlabel='Simulation time s',ylabel='Displacement / ε')
a=ax[1,1]
d=1.
b=delta(768,d,1e-10,0,1)
v=sum(delta(768,d,.005,0,s) for s in (1,-1))/2-b
dt=np.load('delay_768_1.0_0.005_0_1_1e-05.npz')['t'][1]
u=np.gradient(b,dt)
x=np.load('delay_768_1.0_0.005_0_1_1e-05.npz')['t']
x=x[abs(x-d-np.pi)<.4]
a.plot(x,v,color=extra,label='Change in response',lw=2)
a.plot(x,u*np.dot(u,v)/np.dot(u,u),color=amber,ls='--',label='Timing fit')
a.set(xlabel='Simulation time s',ylabel='Response difference')
a.legend(frameon=False,loc='upper left',fontsize=9)
fig.text(.065,.028,'κ = 1/3    •    K = 36    •    768 angles    •    Strong launch ε = 0.005    •    Probe launched at s = 1',color='#adc1ce')
fig.savefig('split.png',dpi=120)
