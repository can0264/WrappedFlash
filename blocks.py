"""Fast block labels and exhaustive pairwise verification."""
import numpy as np
from itertools import product

def blocks(y, width, period):
    y=np.asarray(y)
    if not 0<=width<period or not len(y): return None
    r,idx=np.unique(y%period,return_inverse=True)
    cuts=np.diff(np.r_[r,r[0]+period])>=period-width
    if not cuts.any(): return None
    s=r[(np.flatnonzero(cuts)[0]+1)%len(r)]
    label=np.r_[0,np.cumsum(cuts[:-1])]%cuts.sum()
    return label[idx],s+(y-s)%period

if __name__=='__main__':
    shifts=7*np.array([(0,)+v for v in product([-1,0,1],repeat=3)])
    count=0
    for y in product(range(7),repeat=4):
        y=np.array(y); z=y+shifts
        for w in range(7):
            b=z[np.ptp(z,axis=1)<=w]
            result=blocks(y,w,7)
            assert (result is None)==(len(b)==0)
            if len(b):
                g,x=result
                dif=b[:,:,None]-b[:,None,:]
                keep=g[:,None]==g[None,:]
                assert np.array_equal(keep,np.ptp(dif,axis=0)==0)
                assert np.array_equal((x[:,None]-x[None,:])[keep],dif[0][keep])
            count+=1
    print('Fast block checks passed:',count)
