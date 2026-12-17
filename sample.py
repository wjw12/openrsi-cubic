"""Independent compensated Gaussian plaquette draws and conditional root integrals."""
from multiprocessing import Pool
import numpy as np
from scipy.linalg import expm
from scipy.special import roots_legendre


def integrate(coeff, roots, var, h):
    """Return signed mass/M, negative mass/M and squared-root-slope estimate."""
    n = len(coeff)-1
    d = np.arange(n+1)-n/2
    products = np.outer(coeff,coeff)*np.exp(.5*var*(d[:,None]+d)**2)
    mass = products.sum()
    assert mass>0
    signed = (products*np.exp(h*(d[:,None]-d))).sum()/mass
    if not len(roots):
        return signed, 0., 0.
    phi = lambda x: np.exp(-.5*x*x/var)/np.sqrt(2*np.pi*var)
    cuts = np.sort(np.r_[roots-h,roots+h]).reshape(-1,2)
    # Sorted simple-root crossing events toggle the sign at every cut.
    nodes,weights = RULE
    mid,rad = cuts.mean(axis=1), (cuts[:,1]-cuts[:,0])/2
    y = mid[:,None]+rad[:,None]*nodes
    F = lambda x: np.exp(x[...,None]*d)@coeff
    neg = -(rad @ (phi(y)*F(y-h)*F(y+h)) @ weights)/mass
    slope = np.exp(roots[:,None]*d)@(coeff*d)
    cubic = 8/3*(phi(roots)@(slope*slope))/mass
    return signed,neg,cubic


RULE = roots_legendre(24)
OCC = ((np.arange(16)[:,None]>>np.arange(4))&1)
COUNTS = OCC.sum(1)
PAIR = (OCC[:,None,:]+OCC[None,:,:]-1).reshape(-1,4)
CHARGE = (COUNTS[:,None]-COUNTS).ravel()


def compound(t):
    idx = [np.flatnonzero(a) for a in OCC]
    return np.array([[np.linalg.det(t[np.ix_(i,j)]) if len(i)==len(j) else 0.
                      for j in idx] for i in idx])


def setup(m):
    dt = 2./m
    k = np.eye(4)
    t = expm(dt*(np.roll(k,1,0)+np.roll(k,-1,0)))
    step = compound(t)
    weight = np.exp(.5*dt*3*(PAIR*PAIR).sum(1))
    a = weight[:,None]*np.kron(step,step)
    powers = [np.eye(256)]
    for _ in range(m):
        powers.append(powers[-1]@abs(a))
    total = np.trace(powers[m])
    charge_trace = np.diag(np.linalg.matrix_power(a,m))
    signed = np.array([charge_trace @ np.exp(h*CHARGE) for h in [0.,.6]])/total
    # Proposals never couple distinct particle counts.
    index = np.zeros((256,36),int)
    for i in range(256):
        js = np.flatnonzero(a[i])
        index[i,:len(js)] = js
        index[i,len(js):] = js[-1]
    cols = abs(a)[np.arange(256)[:,None],index]
    cols[:,1:] *= index[:,1:] != index[:,:-1]
    return t, step, powers, total, signed, index, cols


def draw(setup, rng, size, fields_only=False):
    t, step, powers, total, signed, index, cols = setup
    m = len(powers)-1
    path = np.empty((m,size),int)
    path[0] = rng.choice(256,size,p=powers[-1].diagonal()/total)
    for i in range(1,m):
        at = path[i-1]
        loc = index[at]
        weights = cols[at]*powers[m-i][loc,path[0,:,None]]
        c = np.cumsum(weights,axis=1)
        path[i] = loc[np.arange(size),np.sum(c < rng.random((size,1))*c[:, -1:],axis=1)]
    fields = rng.standard_normal((m,size,4))*np.sqrt(6/m)+(6/m)*PAIR[path]
    if fields_only:
        return fields
    # Row scaling before multiplication by the kinetic operator.
    positive = np.eye(16)
    up = dn = np.eye(4)
    for f in fields:
        positive = (positive*np.exp(f@OCC.T)[:,None,:])@abs(step)
        up = (up*np.exp(f)[:,None,:])@t
        dn = (dn*np.exp(-f)[:,None,:])@t
    norm = np.trace(positive,axis1=1,axis2=2)
    accept = (np.linalg.det(np.eye(4)+up)/norm)**2
    assert accept.max() <= 1+1e-6
    return fields, up, dn, norm, accept


def residual(fields,step):
    m,size,_ = fields.shape
    mean = fields.sum(axis=(0,2))/4
    coeff = np.ones((size,5))
    for j in (1,2,3):
        ids = np.flatnonzero(COUNTS==j)
        transfer = step[np.ix_(ids,ids)]
        result = np.eye(len(ids))
        for f in fields:
            result = (result*np.exp((f-mean[:,None]/m)@OCC[ids].T)[:,None,:])@transfer
        coeff[:,j] = np.trace(result,axis1=1,axis2=2)
    return coeff


def conditional(coeff):
    d = np.arange(5)-2
    gram = np.exp(.75*(d[:,None]+d)**2)
    mass = np.sum((coeff@gram)*coeff,1)
    assert min(mass)>0
    vals = np.zeros((len(coeff),5))
    for col,h in [(0,.6),(2,.01)]:
        vals[:,col] = np.sum((coeff@(gram*np.exp(h*(d[:,None]-d))))*coeff,1)/mass
    # Nonnegative coefficients preclude positive roots. Trace of exterior
    # powers one and three is nonnegative on this bipartite plaquette.
    for i in np.flatnonzero(np.min(coeff,axis=1)<0):
        c = coeff[i]
        z = np.roots(c[::-1])
        r = np.log(z.real[(z.imag==0)&(z.real>0)])
        if len(r):
            assert len(r)%2==0
            for col,h in [(0,.6),(2,.01)]:
                test, vals[i,col+1], vals[i,4] = integrate(c,r,1.5,h)
                assert abs(test-vals[i,col])<1.e-7
    return vals


def worker(job):
    m,seed,power = job
    init = setup(m)
    rng = np.random.default_rng(seed)
    runs = []
    for _ in range(2**(power-10)):
        f,u,d,norm,p = draw(init,rng,1024)
        choose = p > rng.random(len(p))
        if seed%2:
            # Independent direct spin determinants, no root integration.
            w = np.exp(f.sum((0,2))-4*.6)/norm**2
            w *= np.linalg.det(np.eye(4)+np.exp(.6)*u)*np.linalg.det(np.eye(4)+np.exp(.6)*d)
            runs.append(np.stack([p,w,np.maximum(-w,0)],1))
        else:
            vals = conditional(residual(f[:,choose,:],init[1]))
            runs.append(vals)
    return np.vstack(runs)


def stats(z):
    return z.mean(0), z.std(0,ddof=1)/np.sqrt(len(z))


def report(m,raw,out):
    z0,zh = setup(m)[4]
    true = [z0,zh,zh/z0]
    y,sy = stats(raw)
    a,sa = stats(out)
    errors = abs(np.array([y[0],y[1],a[0]])-true)
    limits = 5*np.array([sy[0],sy[1],sa[0]])+1e-7
    neg,sd = y[2]/z0,sy[2]/z0
    draws = np.count_nonzero(raw[:,2])
    roots = np.count_nonzero(out[:,4])
    scaled = np.log1p(2*a[3]/a[2])/.01**3
    print('mesh, direct proposals, accepted in other stream',m,len(raw),len(out))
    print('trace Z0/proposal, Zh/proposal, Zh/Z0',*true)
    print('sampled estimates',y[0],y[1],a[0],'absolute errors',*errors,'limits',*limits)
    print('direct negative count, B/Z0 and SE',draws,neg,sd)
    print('conditional B/Z0 and SE',a[1],sa[1],'absolute integral/Z0',a[0]+2*a[1])
    print('positive root observations, C, SE, loss(.01)/.01^3',roots,a[4],sa[4],scaled)
    checks = (bool(np.all(errors<limits)),bool(draws>=20 and abs(neg-a[1])<5*np.hypot(sd,sa[1])+1e-7),
              bool(roots>=100 and sa[4]<.2*a[4]),bool(abs(scaled-a[4])<.03*a[4]))
    print('trace, negative, coefficient precision, cubic consistency',checks,flush=True)


if __name__=='__main__':
    with Pool(5) as pool:
        for m in (4,8,16):
            jobs = [(m,26500+m*100+2*j+r,16) for r in (0,1) for j in range(4)]
            x = pool.map(worker,jobs)
            report(m,np.vstack(x[4:]),np.vstack(x[:4]))
