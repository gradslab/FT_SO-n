"""Independent direct physical fixed-axis solver; no auxiliary trajectories."""
import numpy as np
from scipy.integrate import solve_ivp
from time import perf_counter

def sp(x,p): return np.sign(x)*abs(x)**p

def control(theta,w,g,mode):
    x=2*np.tan(theta/2); A=1+x*x; E=1+x*x/4; s=A**((g-1)/2)
    H=s*x; d=s*(1+g*x*x)/A; dd=(g-1)*s*x*(3+g*x*x)/A**2
    H1=d*E; H2=dd*E**2+d*x*E/2
    eta=H1*w
    v=-2*H-2.5*eta if mode=='linear' else -2*sp(H,.65/1.35)-2.5*sp(eta,.65)
    if mode=='FxT': v-=.8*sp(H,1.35/.65)+.8*sp(eta,1.35)
    return (v-H2*w*w)/H1

def trial(theta,w,g,mode,T=20,rtol=1e-8,atol=1e-10):
    def rhs(t,z): return [z[1],control(*z,g,mode)]
    def boundary(t,z): return np.pi-abs(z[0])
    boundary.terminal=True; boundary.direction=-1
    def entry(t,z): return max(2*np.sqrt(2)*abs(np.sin(z[0]/2)),abs(z[1]))-1e-4
    entry.terminal=True; entry.direction=-1
    sol=solve_ivp(rhs,[0,T],[theta,w],method='Radau',rtol=rtol,atol=atol,max_step=.02,events=[entry,boundary],dense_output=True)
    ts=np.unique(np.r_[sol.t,np.linspace(0,sol.t[-1],int(sol.t[-1]/.01)+1)])
    z=sol.sol(ts); u=np.array([control(*v,g,mode) for v in z.T]); e=np.maximum(2*np.sqrt(2)*np.abs(np.sin(z[0]/2)),abs(z[1])); ids=np.flatnonzero(e>1e-4); j=ids[-1]+1 if len(ids) else 0
    settled=sol.t_events[0][0] if len(sol.t_events[0]) else np.nan
    return sol.success,sol.t[-1],len(sol.t),settled,max(abs(u)),max(abs(z[0])),sol.message
if __name__=='__main__':
    for deg,w,g,mode,T in [(165,0,.25,'FT',60),(165,0,3,'FT',60),(179,.5,.5,'FxT',20),(179,.5,1,'FxT',20),(179,.5,2,'FxT',20),(0,100,1,'FxT',20)]:
        t=perf_counter(); print(deg,w,g,mode,trial(np.deg2rad(deg),w,g,mode,T),perf_counter()-t,flush=True)
