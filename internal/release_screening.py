"""Fast cumulative-release solver for model screening.

Same cylindrical mass balance as reversible_binding; interleaved states allow
LSODA's banded Jacobian. Optional Numba accelerates the RHS, but is not required.
The optional receiver compartment is a serial first-order observation delay,
not a mechanistic membrane diffusion model or a change in polymer binding.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import norm
try:
    from numba import njit
except ImportError:
    def njit(*args, **kwargs):
        return lambda function: function


@njit(cache=True)
def _rhs(t, y, n, N, d, speed, kon, koff, tau):
    dr = 1.0/N
    outer = min(n*dr, max((n-1)*dr, 1-speed*t))
    volumes = np.empty(n)
    for i in range(n):
        volumes[i] = ((i+1)**2-i**2)*dr**2
    volumes[-1] = max(outer**2-((n-1)*dr)**2, 1e-6*volumes[-1])
    dy = np.zeros(len(y))
    for i in range(n):
        exchange = kon*y[2*i]-koff*y[2*i+1]
        dy[2*i] -= exchange
        dy[2*i+1] += exchange
    for i in range(n-1):
        distance = dr if i < n-2 else (dr+outer-(n-1)*dr)/2
        flow = d*2*(i+1)*dr*(y[2*i]/volumes[i]-y[2*i+2]/volumes[i+1])/distance
        dy[2*i] -= flow
        dy[2*i+2] += flow
    permeability = 2*d/max(outer-(n-1)*dr,.01*dr)
    freeout = 2*outer*(permeability+speed)*y[2*n-2]/volumes[-1]
    boundout = 2*outer*speed*y[2*n-1]/volumes[-1]
    dy[2*n-2] -= freeout
    dy[2*n-1] -= boundout
    dy[2*n] = freeout+boundout
    if tau > 0:
        dy[2*n+1] = (y[2*n]-y[2*n+1])/tau
    return dy


def one_radius(times, radius, D, v, fraction, koff, *, N=100, tau=0., rtol=1e-7, atol=1e-10):
    times = np.asarray(times,float)
    if np.any(np.diff(times)<0) or np.any(times<0):
        raise ValueError('Times must be sorted and nonnegative')
    kon = fraction/(1-fraction)*koff
    volume = np.diff((np.arange(N+1)/N)**2)
    y = np.zeros(2*N+1+(tau>0))
    y[:2*N:2], y[1:2*N:2] = volume*(1-fraction),volume*fraction
    values = np.zeros(len(times))
    start = 0.
    for n in range(N,0,-1):
        event = (1-(n-1)/N)*radius/v if v else np.inf
        end = min(times[-1],event)
        indices = np.flatnonzero((times>=start)&(times<=end))
        if end>start:
            sol = solve_ivp(_rhs,(start,end),y,args=(n,N,D/radius**2,v/radius,kon,koff,tau),
                            method='LSODA',lband=2,uband=2,rtol=rtol,atol=atol,dense_output=True)
            if not sol.success:
                raise RuntimeError(sol.message)
            if len(indices): values[indices]=sol.sol(times[indices])[-1]
            y=sol.y[:,-1]
        elif len(indices): values[indices]=y[-1]
        if end<event: break
        y[2*n] += y[2*n-2]+y[2*n-1]
        y=np.r_[y[:2*n-2],y[2*n:]]
        start=end
        if n==1:
            after=times>=end
            values[after]=y[0] if tau==0 else y[0]+(y[1]-y[0])*np.exp(-(times[after]-end)/tau)
            break
    return 100*values


def release(times, D, v, fraction=.1388, koff=0., lag=0., tau=0., *, N=100, bins=7):
    if D<0 or v<0 or not 0<=fraction<1 or koff<0 or lag<0 or tau<0:
        raise ValueError('Invalid physical parameter')
    times=np.asarray(times,float)
    shifted,inverse=np.unique(np.maximum(times-lag,0),return_inverse=True)
    sizes=norm.ppf((np.arange(1000)+.5)/1000,loc=1.27,scale=.17)
    weights,edges=np.histogram(sizes,bins=bins)
    radii=(edges[:-1]+edges[1:])/2
    result=np.zeros(len(shifted))
    for radius,weight in zip(radii,weights):
        result+=weight/1000*one_radius(shifted,radius,D,v,fraction,koff,N=N,tau=tau)
    return result[inverse]
