"""Run from this directory. Python 3, numpy and matplotlib. No downloads."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from itertools import product
import csv
from pathlib import Path
P=128
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
blue,orange,gray='#006d77','#bf4e23','#56657a'
def lifts(y,W,p=P):
    starts=np.unique(y)
    a=(y[None,:]-starts[:,None])%p+starts[:,None]
    return a[np.ptp(a,axis=1)<=W]
def check():
    count=0
    for y in product(range(7),repeat=4):
        y=np.array(y)
        z=y+7*np.array([(0,)+v for v in product([-1,0,1],repeat=3)])
        for w in range(7):
            a=lifts(y,w,7); b=z[np.ptp(z,axis=1)<=w]
            assert set(map(tuple,a-a[:,:1]))==set(map(tuple,b-b[:,:1]))
            count+=1
    print('Exhaustive cases:',count)
def render(rng,y,amp):
    # Two contiguous frames: top/bottom clipping is avoided by using both.
    n=len(y); rows=np.arange(2*P)[None,:,None]; cols=np.arange(24)[None,None,:]
    bg=85+27*np.sin(cols*.53+rows*.043+rng.uniform(0,6.28,(n,1,1)))

    bg=np.tile(bg[:,:P],(1,2,1))
    flash=amp*np.exp(-0.5*((rows-(P//2+y[:,None,None]))/1.35)**2)
    im=np.clip(np.rint(bg+flash+rng.normal(0,12,(n,2*P,24))),0,255).astype('uint8')
    diff=im.astype(float)[:,:P]-im[:,P:]
    est=(np.abs(diff.mean(2)).argmax(1)-P//2)%P
    return est,im
def trial(y,t,B,e):
    i,j=np.triu_indices(len(y),1); truth=t[j]-t[i]; d=y[j]-y[i]
    a=lifts(y,B+2*e); none=np.zeros(len(i),bool); allp=~none
    short=(d+P//2)%P-P//2
    order=np.sort(np.unique(y)); gaps=np.diff(np.r_[order,order[0]+P])
    start=order[(gaps.argmax()+1)%len(order)]; z=(y-start)%P
    yield 'Raw',d,allp,truth
    yield 'Shortest',short,allp,truth
    yield 'Largest gap',z[j]-z[i],allp,truth
    yield 'Pair only',short,(np.abs(short)<P-B-2*e)&(np.abs(short)<=B+2*e),truth
    if len(a):
        ds=a[:,j]-a[:,i]; keep=np.ptp(ds,axis=0)==0
        yield 'Unique only',ds[0],allp if len(a)==1 else none,truth
        yield 'Consensus',ds[0],keep,truth
    else:
        for m in ['Unique only','Consensus']:yield m,d,none,truth
def run():
    rng=np.random.default_rng(71831); records=[]; examples=None
    for n in [4,8,16]:
      for B in [48,72,88,104,112]:
        for rep in range(500):
            t=np.r_[0,B,rng.integers(0,B+1,n-2)];rng.shuffle(t);t+=rng.integers(P)
            y=t%P
            cases=[('Exact',y,B,0)]
            if n==8 and B==88:
                for amp in [64,16,8]:
                    v,im=render(rng,y,amp)
                    cases.append(('Image'+str(amp),v,B,2))
                    if rep==0 and amp==64:examples=im
                cases.extend([('Under',y,72,0),('Over',y,104,0)])
            for kind,v,b,e in cases:
                ok=int(np.max(np.abs((v-y+64)%128-64))<=e)
                for name,pred,k,truth in trial(v,t,b,e):
                    err=np.abs(pred-truth)
                    records.append((kind,n,B,rep,name,len(k),int(k.sum()),int(((err>=64)&k).sum()),int(((err>2*e)&k).sum()),int(err[k].sum()),ok))
    with open('trials.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('case n span trial method pairs accepted slips beyond_bound abs_sum detector_ok'.split());w.writerows(records)
    groups={}
    for kind,n,B,rep,m,*v in records:groups.setdefault((kind,n,B,m),[]).append(v)
    out={}
    for key,v in groups.items():
        x=np.array(v);p,a,s,h,d,o=x.sum(0)
        out[key]=[100*a/p,100*s/max(a,1),100*h/max(a,1),d/max(a,1),100*o/len(v),100*np.std(x[:,1]/x[:,0],ddof=1)/len(v)**.5]
    with open('summary.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('case n span method coverage slip_rate violation_rate mae good_arrays coverage_se'.split())
        for k,v in out.items():w.writerow([*k,*v])
    fig,axs=plt.subplots(1,2,figsize=(7,2.35),layout='constrained')
    for m,c,marker in [('Consensus',blue,'o'),('Pair only',gray,'s'),('Unique only',orange,'^')]:
        for ax,xx,keys in [(axs[0],[48,72,88,104,112],[(8,b) for b in [48,72,88,104,112]]),(axs[1],[4,8,16],[(n,88) for n in [4,8,16]])]:
            vs=np.array([out['Exact',n,b,m] for n,b in keys])
            ax.errorbar(xx,vs[:,0],yerr=1.96*vs[:,5],label=m,color=c,marker=marker,ms=4,lw=1.5,capsize=2)
            ax.set(ylim=(-3,105),xticks=xx);ax.grid(axis='y',alpha=.22)
    axs[0].set(xlabel='True span B (rows), N = 8',ylabel='Accepted pairs (%)')
    axs[1].set(xlabel='Number of cameras, B = 88');axs[1].legend(fontsize=7,loc='lower right')
    fig.savefig('coverage.pdf');plt.close(fig)
    fig,ax=plt.subplots(1,3,figsize=(7,1.85),layout='constrained')
    for u,k in zip(ax,[0,1,2]):
        im=examples[k];u.imshow(im.T,cmap='gray',vmin=20,vmax=180,aspect='auto',extent=(0,256,0,24))
        u.axvline(128,color='#f2b345',lw=1);u.set(yticks=[],xticks=[0,128,256],xlabel='Readout row',title='Camera '+str(k+1))
    fig.savefig('strips.pdf',dpi=250);plt.close(fig)
if __name__=='__main__':
    check();run()
