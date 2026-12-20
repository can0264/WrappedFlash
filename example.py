import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(3.32,1.42),layout='constrained')
for y,pts in [(1,[0,8,56,72]),(0,[128,136,56,72])]:
    ax.hlines(y,0,136,color='#c2c9d1',lw=.8)
    for start,c in [(0,'#006d77'),(2,'#bf4e23')]:
        ax.plot(pts[start:start+2],[y,y],color=c,marker='o',ms=4,lw=2)
    for x,label in zip(pts,'ABCD'):
        ax.text(x,y+.17,label,ha='center',size=7,color='#132942')
ax.set(yticks=[0,1],yticklabels=['Cut at 56','Cut at 0'],xticks=[0,32,64,96,128],ylim=(-.35,1.6),xlim=(-6,143),xlabel='Lifted event time (rows)')
ax.tick_params(labelsize=7,length=2);ax.xaxis.label.set_size(8)
for k in ['left','right','top']:ax.spines[k].set_visible(False)
fig.savefig('example.pdf')
