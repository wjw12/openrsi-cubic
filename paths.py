"""Selected histories. Independent two-spin determinant quadrature on both graphs."""
import numpy as np
from scipy.special import roots_hermitenorm, roots_legendre
from scipy.linalg import expm
from scipy.optimize import brentq
from sample import integrate


def transfer(n, seed, strength):
    if n==4:
        k = np.eye(n)
        k = np.roll(k,1,0)+np.roll(k,-1,0)
        ring = [0,1,2,3]
    else:
        q = np.eye(4)
        q = np.roll(q,1,0)+np.roll(q,-1,0)
        k = np.kron(np.eye(4),q)+np.kron(q,np.eye(4))
        ring = [0,1,5,4]
    u = expm(k/4)
    pulses = np.zeros((4,n))
    for i,occupied in enumerate(([0,2],[1,2],[1,3],[2,3])):
        pulses[i,ring] = -strength
        for j in occupied:
            pulses[i,ring[j]] = strength
    pulses += .08*np.random.default_rng(seed).standard_normal(pulses.shape)
    pulses -= pulses.mean()
    def product(sign):
        x = np.eye(n)
        for f in pulses:
            x = (x*np.exp(sign*f))@u
        return x
    return product(1), product(-1)


def check(n,up,down):
    h,var = .2,3./n
    eig = np.linalg.eigvals(up)
    roots = -np.log(-eig.real[(eig.real<0)&(eig.imag==0)])
    if len(roots)!=2 or max(abs(roots))>8:
        return
    c = np.poly(-eig).real
    signed,neg,cubic = integrate(c,roots,var,h)
    if not cubic>1.e-10:
        return
    # Direct spin fields including the mean ramp. Density not included.
    det = lambda x,y: np.linalg.det(np.eye(n)+np.exp(np.asarray(x)[...,None,None])*y)
    product = lambda x,t: np.exp(-n*t)*det(t+x,up)*det(t-x,down)
    x,w = roots_hermitenorm(80)
    w /= np.sqrt(2*np.pi)
    norm = w@product(x*np.sqrt(var),0.)
    direct = w@product(x*np.sqrt(var),h)/norm
    grid = np.linspace(-9,9,3601)
    samples = det(grid,up)
    intervals = np.where(samples[1:]*samples[:-1]<0)[0]
    assert len(intervals)==2
    rr = np.array([brentq(lambda t:det(t,up),grid[i],grid[i+1]) for i in intervals])
    phi = lambda x: np.exp(-x*x/(2*var))/np.sqrt(2*np.pi*var)
    a,b = roots_legendre(48)
    rawneg = 0.
    for lo,hi in np.sort(np.r_[rr-h,rr+h]).reshape(-1,2):
        nodes = (lo+hi+(hi-lo)*a)/2
        rawneg -= (hi-lo)/2 * b@(phi(nodes)*product(nodes,h))/norm
    cofactor = 0.
    for r in rr:
        z = np.exp(r)*up
        slope = 0.
        for i in range(n):
            m = z+np.eye(n)
            m[i] = z[i]
            slope += np.linalg.det(m)
        cofactor += 8/3*phi(r)*np.exp(-n*r)*slope**2/norm
    error = max(abs(signed-direct),abs((signed+2*neg)-(direct+2*rawneg)))
    return np.array([cubic,error,abs(cubic/cofactor-1),abs(neg-rawneg)])


if __name__=='__main__':
    for n in (4,16):
        found = []
        for strength in (1.6, 1.8, 2., 2.2, 2.4, 2.6, 2.8, 3., 3.2):
            for seed in range(71,111):
                row = check(n,*transfer(n,seed,strength))
                if row is not None:
                    found.append(row)
            if len(found)>=5:
                break
        print('sites, pulse magnitude through, cases',n,strength,len(found))
        if found:
            f = np.array(found)
            print('conditional coefficient range',f[:,0].min(),f[:,0].max())
            print('max integral, relative slope-sum, negative errors',*f[:,1:].max(0))
        print('path gate',len(found)>=5 and f[:,1].max()<1e-6 and f[:,2].max()<1e-4)
