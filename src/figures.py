"""Dimensionless figures for the verification notes and study guide."""
from pathlib import Path
from experiments import f, df, half_limit
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap as Map
from matplotlib.collections import PolyCollection, LineCollection

OUT = None

ink,teal,orange,grey,grid='#142f46','#00746e','#b34427','#415c6d','#d4e2e5'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'mathtext.fontset':'stix',
    'text.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,'axes.edgecolor':grey,
    'xtick.color':grey,'ytick.color':grey,'axes.spines.top':False,'axes.spines.right':False,
    'axes.linewidth':0.8,'axes.titleweight':'bold','axes.titlesize':10.5,
    'xtick.labelsize':9,'ytick.labelsize':9,'axes.labelsize':11,'axes.axisbelow':True,
    'savefig.dpi':340,'lines.solid_capstyle':'round','axes.unicode_minus':True})


def save(fig,name,pad=.03):
    fig.savefig(OUT/(name+'.png'),bbox_inches='tight',pad_inches=pad,facecolor='white')
    plt.close(fig)


def gridlines(ax):
    ax.grid(axis='y',color=grid,lw=.7)
    ax.tick_params(length=3)


def fields(n,extent=1.50):
    xy=np.linspace(-extent,extent,n)
    X,Y=np.meshgrid(xy,xy)
    r=np.hypot(X,Y)
    p=np.divide(df(r),r,out=np.zeros_like(r),where=r!=0)
    return X,Y,X*p,-(Y*p)**2
div=Map.from_list('expansion',[orange,'#df8863','#fbfaf5','#68b7b2',teal],N=601)


def cover():
    # Oblique projection of a computed scalar field. Only a sampling of mesh lines is drawn.
    X,Y,T,_=fields(221,1.54)
    U=X+.52*Y
    W=.33*Y+.017*X+.255*T
    fig,ax=plt.subplots(figsize=(10,5.4))
    # Painter's algorithm orders ribbons in y from the back to the front.
    verts=[]; shades=[]; edges=[]; widths=[]
    for j in range(len(X)-2,-1,-1):
        for i in range(len(X)-1):
            corners=[(j,i),(j,i+1),(j+1,i+1),(j+1,i)]
            verts.append([(U[u,v],W[u,v]) for u,v in corners])
            val=sum(T[u,v] for u,v in corners)/4
            rgba=div(.5+val/8.01)
            shades.append(rgba)
            edges.append(rgba)
            widths.append(.32)
    # Draw bands separately to maintain occlusion of grid lines by nearer facets.
    n=len(X)-1
    for k in range(n):
        lo=k*n; hi=lo+n; j=n-1-k
        polys=PolyCollection(verts[lo:hi],facecolors=shades[lo:hi],edgecolors=edges[lo:hi],
                             linewidth=widths[lo:hi],zorder=2*k+1)
        ax.add_collection(polys)
        if j%5==0:
            ax.plot(U[j,:],W[j,:],color=ink,alpha=.57,lw=.37,zorder=2*k+2)
        ll=LineCollection([[(U[j,i],W[j,i]),(U[j+1,i],W[j+1,i])]
                               for i in range(0,n+1,5)],colors=ink,lw=.38,alpha=.48,zorder=2*k+2)
        ax.add_collection(ll)
    ax.set_xlim(-2.39,2.39); ax.set_ylim(-1.18,1.18); ax.set_aspect('equal'); ax.axis('off')
    save(fig,'expansion_surface',0)


def cones():
    fig,aa=plt.subplots(1,3,figsize=(8,2.55))
    fig.subplots_adjust(wspace=.23)
    for ax,b in zip(aa,[0,-.75,-1.5]):
        ax.set_xlim(-1.25,2.85); ax.set_ylim(-.24,1.28)
        ax.axis('off')
        ax.fill([0,-b-1,-b+1],[0,1,1],color='#dcf0ed')
        for d in (-1,1):
            ax.plot([0,-b+d],[0,1],color=teal,lw=2)
            ax.text(-b+d,1.035,f'{-b+d:g}'.replace('-','−'),ha='center',va='bottom',
                    color=teal,fontsize=10,weight='bold')
        ax.plot([0,-b],[0,1],ls=(1,(3,2)),color=orange,lw=1.8,zorder=3)
        ax.annotate('',(2.79,0),(-1.22,0),arrowprops=dict(arrowstyle='->',color=grey,lw=1.0))
        ax.annotate('',(0,1.02 if b==-.75 else 1.23),(0,0),arrowprops=dict(arrowstyle='->',color=grey,lw=.85),zorder=1)
        ax.text(.17 if b==-.75 else -.15,.81,r'$t$',ha='center',fontsize=12)
        ax.text(2.7,-.04,r'$x$',ha='center',va='top',fontsize=12)
        ax.text(.5,-.04,r'$\beta='+str(b)+'$',transform=ax.transAxes,ha='center',fontsize=13)
    save(fig,'local_cones')


def wall():
    fig,a=plt.subplots(1,2,figsize=(8.1,2.70))
    fig.subplots_adjust(wspace=.27)
    u=np.linspace(0,2,1500)
    for ax in a:
        gridlines(ax);ax.axvline(1,lw=1,color=grey,ls=':')
        ax.set_xticks([0,.5,1,1.5,2]);ax.set_xlim(0,2)
        ax.set_xlabel('$r_s/R$',labelpad=1)
    for k,c,ls in [(2,grey,':'),(4,orange,'--'),(8,teal,'-')]:
        a[0].plot(u,f(u,k),color=c,lw=2,ls=ls,label=f'$\\sigma R={k}$')
        a[1].plot(u,-df(u,k),color=c,lw=2,ls=ls)
    a[0].set_ylim(-.035,1.06);a[1].set_ylim(-.12,4.25)
    a[0].legend(loc='lower left',frameon=False,fontsize=10,borderaxespad=.3)
    a[0].set_title('Profile   $f(r_s)$',loc='left')
    a[1].set_title("Gradient magnitude   $-R f'(r_s)$",loc='left')
    save(fig,'shape')


def maps():
    X,Y,T,E=fields(701)
    cmap=Map.from_list('energy',['#431d42','#8c3c56','#de764d','#f3c195','#fbfaf5'])
    fig,a=plt.subplots(1,2,figsize=(8.65,3.66))
    fig.subplots_adjust(wspace=.33,bottom=.19,top=.875,left=.08,right=.95)
    for ax,arr,cm,lo,hi,ttl,tck in zip(a,[T,E],[div,cmap],[-4,-16],[4,0],
            ['Expansion   $R\\Theta$','Energy density   $32\\pi R^2\\mathcal{E}$'],
            [[-4,-2,0,2,4],[-16,-12,-8,-4,0]]):
        im=ax.imshow(arr,origin='lower',extent=[-1.5,1.5,-1.5,1.5],vmin=lo,vmax=hi,cmap=cm)
        for spn in ax.spines.values():spn.set_visible(True);spn.set_color('#aec2c6')
        ax.set_title(ttl,loc='left',fontsize=10.5,pad=11)
        ax.set_xticks([-1,0,1]);ax.set_yticks([-1,0,1]);ax.set_xlabel('$\\xi/R$',labelpad=1);ax.set_ylabel('$y/R$',labelpad=0)
        ax.axhline(0,lw=.6,color=grey,ls=':');ax.axvline(0,lw=.6,color=grey,ls=':')
        ax.scatter([1,0],[0,1],s=22,facecolor='white',edgecolor=ink,linewidth=1.1,zorder=5)
        for x,y,name in [(1,0,'P'),(0,1,'Q')]:
            ax.text(x+.22,y+.11,name,color=ink,weight='bold',fontsize=9,ha='left')
        cb=fig.colorbar(im,ax=ax,fraction=.046,pad=.055,ticks=tck)
        cb.outline.set_visible(False);cb.ax.tick_params(length=2,pad=3)
    save(fig,'wall_maps')


def trip(samples):
    times, speed, position = np.array(samples).T
    peak = np.argmax(speed)
    fig, ax = plt.subplots(figsize=(8.1, 2.55))
    ax.fill_between(times, 0, speed, color="#e0f3ef")
    ax.plot(times, speed, lw=2.3, color=teal)
    ax.axhline(1, lw=1.4, color=orange, ls="--")
    ax.text(times[peak], .36*speed[peak], f"Area = {position[-1]:g} light-years",
            ha="center", weight="bold", color=ink)
    ax.text(.84*times[-1], 1.8, "$c=1$", ha="right", color=orange, fontsize=11)
    ax.annotate(f"Peak $v_s={speed[peak]:g}$", xy=(times[peak], speed[peak]),
                xytext=(.64*times[-1], .94*speed[peak]), fontsize=10,
                arrowprops=dict(arrowstyle="-", color=grey, linewidth=.8))
    ax.set_ylabel("$v_s$")
    ax.set_xlabel("Elapsed coordinate time on the middle leg (years)", fontsize=10)
    ax.set_ylim(0, 1.1*speed[peak])
    ax.set_xlim(0, times[-1])
    gridlines(ax)
    save(fig, "travel_time")


def light(rows):
    fig,a=plt.subplots(1,2,figsize=(8.5,3.03))
    fig.subplots_adjust(wspace=.32)
    for ax,v in zip(a,[.6,2]):
        ax.axvline(1,color=grey,lw=1.1,ls=':')
        for y0,ls in [(0.,'-'),(.4,'--'),(1.45,'-.')]:
            path=np.array([[row[4],row[3]] for row in rows if row[0]==v and row[2]==y0])
            ax.plot(*path.T,color=teal,ls=ls,lw=2 if y0==0 else 1.6)
        if v>1:
            h=half_limit(v,4)
            ax.axvline(h,color=orange,ls=(0,(4,2)),lw=1.4)
            ax.annotate('Forward limit',xy=(h,2.3),xytext=(.09,2.37),fontsize=9,
                        color=orange,arrowprops=dict(arrowstyle='->',color=orange,lw=.9))
        else:
            ax.text(1.055,2.69,'$R$',size=11,color=grey)
        ax.set_title(f'$v_s={v}$',loc='left',fontsize=12,pad=5)
        ax.set_xlim(-.03,2.8);ax.set_ylim(0,3)
        ax.set_xticks([0,1,2]);ax.set_xlabel('$\\xi/R$',labelpad=0);ax.set_ylabel('$t/R$',labelpad=2)
        gridlines(ax)
    save(fig,'outgoing_rays')



def diagnostic(rows, key):
    fig, ax=plt.subplots(figsize=(7.8,2.65))
    series=np.array(rows)
    if key=="tides":
        u=series[:,0]
        for i,(col,style) in enumerate(zip([teal,grey,orange],["-","--","-."])):
            ax.plot(u,series[:,3+i],ls=style,color=col,lw=2,label=f"Mode {i+1}")
        ax.set_xlabel(r"$y/R$ at $\xi=z=0$")
        ax.set_ylabel(r"$R^2\,\lambda_i$")
        ax.legend(ncol=3,frameon=False,loc="lower left",fontsize=9)
        ax.axvline(1,ls=":",color=grey)
    else:
        tt=series[:,1]
        ax.plot(tt,series[:,2]-.6*tt,color=teal,lw=2,label=r"$\xi/R$")
        ax.plot(tt,np.hypot(series[:,3],series[:,4]),color=orange,lw=2,
                ls="--",label=r"$\rho/R$")
        ax.set_ylabel("Comoving position")
        ax.set_xlabel("$t/R$")
        ax.legend(frameon=False,fontsize=11)
    gridlines(ax)
    save(fig,key)



def draw(samples, folder):
    global OUT
    OUT = Path(folder)
    OUT.mkdir(exist_ok=True, parents=True)
    cover()
    cones()
    wall()
    maps()
    trip(samples["trip"])
    light(samples["rays"])
    diagnostic(samples["oblique"],"oblique")
    diagnostic(samples["tides"],"tides")
