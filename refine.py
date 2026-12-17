"""Predeclared two-mesh extension of the weighted proposal benchmark."""
from improve import Pool,np,run,setup
from sample import stats,worker

if __name__=='__main__':
    with Pool(5) as pool:
        for m in (8,16):
            start = 50000+m*100
            total,x2,roots,n = map(sum,zip(*pool.map(run,[(i,m) for i in range(start,start+32)])))
            a = total/n
            se = np.sqrt(np.maximum(x2-n*a*a,0)/(n*(n-1)))
            scaled = np.log1p(2*a[4]/a[3])/.01**3
            data = np.vstack(pool.map(worker,[(m,start+51+2*i,16) for i in range(16)]))
            z0,zh = setup(m)[4]
            d,sd = stats(data)
            neg,sneg = d[2]/z0,sd[2]/z0
            hits = np.count_nonzero(data[:,2])
            print('mesh, n, roots, direct n, direct negatives',m,n,roots,len(data),hits)
            print('unit mass, signed and negative at h=.6 and .01, C\n',a,'\nSE\n',se)
            print('loss(.01)/.01^3',scaled)
            print('direct acceptance, signed, negative (last divided by Z0)',d[0],d[1],neg)
            print('SE',sd[0],sd[1],sneg)
            trace = np.all(abs(d[:2]-[z0,zh])<5*sd[:2]+1e-7) and abs(a[1]-zh/z0)<5*se[1]+1e-7
            print('checks',trace,roots>=100,se[-1]<.2*a[-1],hits>=20,
                  abs(a[2]-neg)<5*np.hypot(se[2],sneg)+1.e-7,
                  abs(scaled-a[-1])<.03*a[-1],flush=True)
