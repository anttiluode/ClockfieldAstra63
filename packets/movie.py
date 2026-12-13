"""Numerical replay. Requires matplotlib and ffmpeg on PATH."""
from packets import run, np, pi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap

bg='#08131e'; white='#f3f5ef'; muted='#9fb4c4'
fig=plt.figure(figsize=(12.8,7.2),dpi=100,facecolor=bg)
def text(x,y,s,c=white,size=12,**kw):
    return fig.text(x,y,s,color=c,fontsize=size,**kw)
text(.052,.93,'CLOCKFIELD   /   02      •      WAVE TRANSPORT', '#74d5cf',11,weight='bold')
text(.05,.851,'Same speed, different interference',size=26,weight='bold')
stamp=text(.95,.86,'',muted,14,ha='right',family='monospace')
text(.05,.04,'Brightness shows the magnitude of the summed field.   Curves show the squared signal at the receiver.',muted,11)
artists=[]
for j,(k,col,title) in enumerate([(0.,'#65e3cf','Flat target    κ = 0'),(1/3,'#ffb35a','Curved target    κ = 1/3')]):
    result,(clock,p,m)=run(k,movie=True)
    data=np.load('frames.npz')
    t=data['t']; y=data['y']
    # Preserve the physical aspect ratio in the x,y plane.
    f=np.abs(data['f'].sum(axis=1))
    power=abs(p+m)**2
    ax=fig.add_axes([.036+.464*j,.284,.464,.452],facecolor=bg)
    center=.268+.464*j
    text(center,.765,title,col,15,weight='bold',ha='center')
    th=np.linspace(0,2*pi,513)
    rad=np.exp(y)
    cm=LinearSegmentedColormap.from_list('pulse',[bg,col,'#fffde8'])
    xx,yy=rad[:,None]*np.cos(th),rad[:,None]*np.sin(th)
    # Display central annular window, interpolation on a fixed XY grid.
    from scipy.ndimage import map_coordinates
    X,Y=np.meshgrid(np.linspace(-1.83,1.83,496),np.linspace(-1.48,1.48,400))
    ly=np.log(np.hypot(X,Y))
    coords=np.array([(ly-y[0])/(y[1]-y[0]),np.arctan2(Y,X)%(2*pi)*512/(2*pi)])
    im=ax.imshow(np.zeros_like(X),cmap=cm,extent=(-1.83,1.83,-1.48,1.48),origin='lower',vmin=0,vmax=1.22)
    for r in [.65,1,1.35]:
        ax.plot(r*np.cos(th),r*np.sin(th),lw=.65,color=muted,alpha=.29)
    ax.scatter([-1,1],[0,0],s=90,facecolors='none',edgecolors=white,linewidths=1.1)
    ax.text(-1.12,-.06,'READ',ha='right',color=white,size=9)
    ax.text(1.12,-.06,'SEND',ha='left',color=white,size=9)
    ax.axis('off')
    graph=fig.add_axes([.09+.464*j,.122,.37,.135],facecolor=bg)
    graph.set(xlim=(2.74,3.54),ylim=(0,4.2),xticks=[2.8,3,3.2,3.4],yticks=[0,2,4])
    graph.tick_params(colors=muted,labelsize=9,length=0,pad=5)
    for sp in graph.spines.values():sp.set_visible(False)
    graph.grid(color='#223846',lw=.8)
    line,=graph.plot([],[],color=col,lw=1.5)
    tag=text(center,.268,'',col,11,ha='center')
    artists.append((f,im,line,power,tag,abs(p)**2+abs(m)**2))
writer=FFMpegWriter(fps=24,codec='libx264',extra_args=['-pix_fmt','yuv420p','-crf','17','-threads','3'])
with writer.saving(fig,'interference.mp4',100):
    for i in list(range(180))+[v for v in range(180,len(t)) for _ in range(3)]+[len(t)-1]*60:
        stamp.set_text('s = %5.3f'%t[i])
        for f,im,line,power,tag,base in artists:
            frame=map_coordinates(f[i],coords,order=1,mode='grid-wrap')
            frame[abs(ly)>1.2]=0
            im.set_data(frame**.55)
            mask=(clock>=2.74)&(clock<=t[i])
            line.set_data(clock[mask],power[mask])
            win=abs(clock-pi)<.40
            if t[i]>=pi+.4:
                tag.set_text('Window ratio   %.4f'% (power[win].sum()/base[win].sum()))
            else: tag.set_text('Receiver  /  arrival window')
        if i==210:fig.savefig('preview.png',dpi=60)
        writer.grab_frame()
