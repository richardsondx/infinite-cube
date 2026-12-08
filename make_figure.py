import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from itertools import product
from spectrum import cube,packet_energy
bg='#101725'; light='#edf4ff'; muted='#9baccc'; grid='#42536c'
colors=['#67e3ac','#fcaf63','#b097ff']
fig=plt.figure(figsize=(12,7.1),facecolor=bg)
ax=fig.add_axes([.05,.18,.50,.65],projection='3d',facecolor=bg)
ax.view_init(23,-60)
def line(a,b,col,w=1,alpha=1):
    p=np.array([a,b]).T
    ax.plot(*p,c=col,lw=w,alpha=alpha,solid_capstyle='round')
for i,r in enumerate([1,2,4,8,32]):
    s=cube(r)
    for a in product([-s,s],repeat=3):
        for j in range(3):
            if a[j]<0:
                b=list(a);b[j]=s
                line(a,b,'#61b9f5',.75, .27+i*.075)
for a in product([-1,1],repeat=3):
    for j in range(3):
        if a[j]<0:
            b=list(a);b[j]=1
            line(a,b,'#a7c1df',.8,.55)
for i,(seq,l) in enumerate([([1,0,0],'Face'),([1,1,0],'Edge'),([1,1,1],'Corner')]):
    xs=np.geomspace(.1,1000,90)
    P=cube(xs[:,None]*np.asarray(seq)[None,:])
    ax.plot(*P.T,lw=2.6,c=colors[i])
    ax.scatter(*seq,c=colors[i],s=46,edgecolors=bg,linewidths=1.1,depthshade=False)
ax.set(xlim=(-1.07,1.07),ylim=(-1.07,1.07),zlim=(-1.07,1.07))
ax.set_box_aspect((1,1,1)); ax.set_axis_off()
fig.text(.05,.93,'The Infinite Cube',color=light,fontsize=29,weight='bold')
fig.text(.05,.879,'The picture has a boundary. The lattice doesn’t.',color=muted,fontsize=13)
for x,n,c in zip([.08,.235,.385],['FACE · 1 axis','EDGE · 2 axes','CORNER · 3 axes'],colors):
    fig.text(x,.19,n,color=c,fontsize=9,weight='bold')
fig.text(.075,.14,'Nested shells are bigger physical boxes, not outer walls.',color=muted,fontsize=10)
ab=fig.add_axes([.59,.27,.35,.43],facecolor=bg)
R=2**np.arange(2,11)
for m,col in [(0,colors[1]),(.25,colors[0]),(1,colors[2])]:
    ab.loglog(R,[packet_energy(r,m) for r in R],'.-',lw=1.8,c=col,label=f'm = {m:g}')
ab.grid(True,which='major',color=grid,alpha=.55,lw=.5)
ab.tick_params(colors=muted,which='both',labelsize=9)
for s in ab.spines.values(): s.set_color(grid)
ab.set_xlabel('Physical support width (lattice cells)',color=muted,labelpad=8)
ab.set_ylabel('RMS energy (lattice units)',color=muted,labelpad=8)
ab.legend(facecolor=bg,edgecolor=grid,labelcolor=light,fontsize=9)
fig.text(.59,.78,'Proof control: same grid, different spectra',color=light,fontsize=13,weight='bold')
fig.text(.59,.74,'Free fields on the unbounded lattice, not Wilson estimates.',color=muted,fontsize=9)
fig.text(.59,.14,'Moving the packet changes nothing. Widening it can expose zero.',color=muted,fontsize=9.5)
fig.text(.05,.055,'DISPLAY   u = (2/π) arctan(x/ℓ)     •     PHYSICS   Original links, distances and Hamiltonian',color='#91bde5',fontsize=10)
fig.savefig('Infinite Cube.png',dpi=165,facecolor=bg)
