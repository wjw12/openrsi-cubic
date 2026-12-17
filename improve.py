"""Integrate the mean also in the unsigned proposal. Four Gaussian slices."""
from multiprocessing import Pool
import numpy as np
from sample import draw,setup,residual,conditional,stats

def run(seed):
    seed,m = seed
    init = setup(m)
    z0 = init[4][0]
    rng = np.random.default_rng(seed)
    d = np.arange(5)-2
    gram = np.exp(.75*(d[:,None]+d)**2)
    def M(c):
        return np.sum((c@gram)*c,axis=1)
    res = []
    for _ in range(64):
        f = draw(init,rng,2048,True)
        c = residual(f,init[1])
        ca = residual(f,abs(init[1]))
        accept = M(c)/M(ca)
        assert min(accept)>0 and max(accept) <=1+1e-12
        res.append(np.column_stack([accept/z0,conditional(c)*accept[:,None]/z0]))
    data = np.vstack(res)
    return data.sum(0),(data**2).sum(0),np.count_nonzero(data[:,-1]),len(data)

if __name__=='__main__':
    with Pool(5) as pool:
        total,x2,roots,n = map(sum,zip(*pool.map(run,[(i,4) for i in range(48100,48132)])))
    a = total/n
    se = np.sqrt(np.maximum(x2-n*a*a,0)/(n*(n-1)))
    scaled = np.log1p(2*a[4]/a[3])/.01**3
    print('n, roots',n,roots)
    print('unit mass, signed and negative at h=.6 and .01, C\n',a,'\nSE\n',se)
    print('loss(.01)/.01^3',scaled)
    print('checks',roots>=100, se[-1]<.2*a[-1],
          abs(a[2]-1.178031174634735e-6)<5*np.hypot(se[2],2.8068166046993423e-7)+1.e-7,
          abs(scaled-a[-1])<.03*a[-1])
