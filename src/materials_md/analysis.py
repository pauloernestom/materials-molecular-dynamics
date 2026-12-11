"""Analysis in Å, ps and eV. Fixed orthorhombic cells for MSD."""
import numpy as np
from ase.geometry import find_mic

def rdf(frames,rmax,bins=100):
    if not frames or not np.isfinite(rmax) or rmax<=0 or not isinstance(bins,int) or bins<1: raise ValueError("Invalid RDF settings")
    edges=np.linspace(0,rmax,bins+1)
    shell=4*np.pi/3*np.diff(edges**3)
    g=[]
    for a in frames:
        n=len(a)
        if n<2 or not all(a.pbc) or not np.allclose(a.cell.array,np.diag(a.cell.lengths())) or rmax>min(a.cell.lengths())/2: raise ValueError("RDF requires periodic orthogonal box and rmax <= half shortest edge")
        i,j=np.triu_indices(n,1)
        _,d=find_mic(a.positions[i]-a.positions[j],a.cell,pbc=True)
        h=np.histogram(d,bins=edges)[0]
        g.append(h/(n*(n-1)/2*shell/a.get_volume()))
    return (edges[1:]+edges[:-1])/2,np.mean(g,axis=0)

def msd(frames,dt,max_lag=None,remove_com=True):
    """Multiple time origins; unwrapped positions and constant cell required."""
    if len(frames)<2 or not np.isfinite(dt) or dt<=0: raise ValueError("Invalid trajectory")
    if any(not np.allclose(a.cell.array,frames[0].cell.array) for a in frames): raise ValueError("MSD requires fixed cell; NPT affine motion not corrected")
    p=np.array([a.positions for a in frames])
    if not np.isfinite(p).all(): raise ValueError("Nonfinite positions")
    if remove_com: p=p-p.mean(axis=1,keepdims=True)
    n=len(p)
    lag=n-1 if max_lag is None else max_lag
    if not isinstance(lag,int) or not 1<=lag<n: raise ValueError("Invalid lag")
    y=np.zeros(lag+1)
    for k in range(1,lag+1): y[k]=np.mean(np.sum((p[k:]-p[:-k])**2,axis=-1))
    return np.arange(lag+1)*dt,y

def diffusion(time,values,start,stop=None):
    """Fit MSD = 6Dt + intercept in a user-selected diffusive interval."""
    t=np.asarray(time,float); y=np.asarray(values,float)
    if t.ndim!=1 or t.shape!=y.shape or not np.isfinite(t).all() or not np.isfinite(y).all() or np.any(np.diff(t)<=0): raise ValueError("Invalid series")
    mask=(t>=start)&(t<=stop if stop is not None else True)
    if mask.sum()<3: raise ValueError("Need at least three fit points")
    slope,b=np.polyfit(t[mask],y[mask],1)
    if slope<0: raise ValueError("Negative diffusion slope")
    residual=y[mask]-(slope*t[mask]+b)
    ss=np.sum((y[mask]-y[mask].mean())**2)
    return {"D_A2_ps":slope/6,"D_cm2_s":slope/6*1e-4,"intercept_A2":b,"r2":1-np.sum(residual**2)/ss if ss>0 else float("nan")}

def energy_drift(time,energy,natoms):
    t=np.asarray(time,float); e=np.asarray(energy,float)
    if t.ndim!=1 or t.shape!=e.shape or len(t)<2 or not np.isfinite(t).all() or not np.isfinite(e).all() or np.any(np.diff(t)<=0) or natoms<=0: raise ValueError("Invalid energy series")
    return {"drift_eV_atom_ps":np.polyfit(t,e-e[0],1)[0]/natoms,"max_deviation_eV_atom":np.max(abs(e-e[0]))/natoms}
