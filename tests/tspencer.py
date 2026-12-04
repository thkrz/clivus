#!/usr/bin/env python3
"""Independent Spencer verification, Python 3, NumPy and SciPy. SI per metre.
Run without arguments for ACADS 1(a) and prescribed 3(b); supply --case JSON
for another slope. Before comparison: published Spencer F relative error <=1%;
CLIVUS versus Spencer |F_C/F_S-1| <=2% (VP8 Spencer 1.277, GLE 1.262).
Algebraic agreement is not physical admissibility. No tension clipping.
Sources: Spencer (1967), https://doi.org/10.1680/geot.1967.17.1.11 ;
Duncan, Wright & Brandon, Soil Strength and Slope Stability, Wiley, 2014;
https://static.rocscience.cloud/assets/verification-and-theory/Slide2/Slide_SlopeStabilityVerification.pdf
Figs 1.3, 8.1 and Tables 1.2, 8.1-3. x increases downhill, z upwards.
JSON: ground and trace [[x,z],...], layers top-down [{bottom:[[x,z],...],
gamma:..., c:..., phi:...}, ...], final layer omits bottom. Optional water
(polyline) OR ru, optional crack_x (prescribed dry vertical cut, not inferred).
By default all trace vertices are slice boundaries; --subdivide refines each
segment. Loads other than self weight are not implemented. For paired tests
solve() also accepts externally prepared slice data without importing CLIVUS.
"""
import argparse
import json
import numpy as np
from scipy.optimize import least_squares, brentq

VALIDATION_TOL, COMPARISON_TOL = .01, .02

def solve(x,z,top,W,c,phi,u,xw):
    """phi in radians. All base resultants act at the midpoint. xw: load arm."""
    x,z,top,W,c,phi,u,xw=map(np.asarray,(x,z,top,W,c,phi,u,xw))
    b=np.diff(x)
    if np.any(b<=0) or W.sum()<=0: raise ValueError('invalid slice widths/load')
    ell=np.hypot(b,np.diff(z)); co=b/ell; si=np.diff(z)/ell
    xm=(x[1:]+x[:-1])/2; zm=(z[1:]+z[:-1])/2
    # Local origin limits cancellation in global moments.
    xw=xw-x[0]; xm=xm-x[0]; xx=x-x[0]; zm=zm-z[0]
    def fields(q):
        F,k=q  # k = tan(lambda), up positive on the left face
        mu=np.tan(phi)/F; S0=(c*ell-u*ell*np.tan(phi))/F
        N=(W+S0*(si-k*co))/(co-mu*si+k*(si+mu*co))
        S=S0+mu*N
        rx=-N*si-S*co; rz=N*co-S*si
        M=xm*rz-zm*rx-xw*W
        return N,rx,M
    def residual(q):
        _,rx,M=fields(q)
        return np.array([rx.sum(),M.sum()/xx[-1]])/W.sum()
    roots=[]
    for q in [(1,-.3),(1.5,0),(.7,-.7),(2,.3)]:
        r=least_squares(residual,q,bounds=([.05,-5],[10,5]),xtol=1e-13,ftol=1e-13,gtol=1e-13)
        roots.append(r)
        if r.success and max(abs(r.fun))<1e-10: break
    r=min(roots,key=lambda a:np.linalg.norm(a.fun)); F,k=r.x
    N,rx,M=fields(r.x); eff=N-u*ell; E=np.cumsum(rx)[:-1]
    with np.errstate(divide='ignore',invalid='ignore'):
        thrust=z[0]+k*xx[1:-1]-np.cumsum(M)[:-1]/E
    inside=np.isfinite(thrust)&(thrust>=z[1:-1]-1e-7)&(thrust<=top[1:-1]+1e-7)
    return dict(F=float(F),lambda_deg=float(np.degrees(np.arctan(k))),converged=bool(r.success and max(abs(r.fun))<1e-10),
        scaled_residual=r.fun.tolist(),min_effective_normal=float(eff.min()),base_positive=bool(np.all(eff>0)),
        tensile_faces=int(sum(E < -1e-9*W.sum())),thrust_outside=int(sum(~inside)), slices=len(W))

def interp(p,x):
    a=np.asarray(p); return np.interp(x,a[:,0],a[:,1])

def make(case,sub=1):
    p=np.asarray(case['trace']); left=case.get('crack_x',p[0,0])
    if not p[0,0]<=left<p[-1,0] or np.any(np.diff(p[:,0])<=0) or sub<1: raise ValueError('invalid trace or crack')
    xs=np.r_[left,p[p[:,0]>left,0]]
    x=np.r_[np.concatenate([np.linspace(a,b,sub,endpoint=False) for a,b in zip(xs[:-1],xs[1:])]),xs[-1]]
    z=interp(p,x); top=interp(case['ground'],x); xm=(x[1:]+x[:-1])/2; zm=(z[1:]+z[:-1])/2
    W=np.zeros_like(xm); moment=W.copy(); c=W.copy(); phi=W.copy()
    upper=top.copy(); mid=interp(case['ground'],xm)
    for layer in case['layers']:
        lo=np.minimum(upper,interp(layer['bottom'],x)) if 'bottom' in layer else z
        mlo=np.minimum(mid,interp(layer['bottom'],xm)) if 'bottom' in layer else np.full_like(mid,-np.inf)
        h=np.maximum(upper-z,0)-np.maximum(lo-z,0); b=np.diff(x)
        w=layer['gamma']*b*(h[:-1]+h[1:])/2
        moment+=w*x[:-1]+layer['gamma']*b*b*(h[:-1]+2*h[1:])/6; W+=w
        mask=(zm<=mid+1e-8)&(zm>mlo+1e-8); c[mask]=layer['c']; phi[mask]=np.radians(layer['phi'])
        upper=lo; mid=mlo
    if np.any(W<=0): raise ValueError('non-positive weight')
    if 'ru' in case and 'water' in case: raise ValueError('choose one pressure model')
    u=9.81*np.maximum(0,interp(case['water'],xm)-zm) if 'water' in case else case.get('ru',0)*W/np.diff(x)
    return x,z,top,W,c,phi,u,moment/W

def cases(n):
    # Reflect the published x about zero. Figure 1.3 prints rounded endpoints.
    x=-np.linspace(51.700,30.027,n+1)
    z=55.527-np.sqrt(30.527**2-(-x-29.104)**2)
    hom=dict(ground=[[-70,35],[-50,35],[-30,25],[-10,25]],trace=np.c_[x,z].tolist(),
             layers=[dict(c=3,phi=19.6,gamma=20)])
    verts=np.array([[-73.31,40],[-63.5,27],[-44,26.5],[-41.85,27.75]])
    # Include seam exit, slope breaks and both path corners without smoothing.
    breaks=np.unique(np.r_[verts[:,0],-67.5,-43.,-44+(.5/1.25)*2.15])
    xs=np.r_[np.concatenate([np.linspace(a,b,max(1,round(n*(b-a)/31.46)),endpoint=False) for a,b in zip(breaks[:-1],breaks[1:])]),breaks[-1]]
    soil=dict(c=28.5,phi=20,gamma=18.84)
    ac=dict(ground=[[-84,40],[-67.5,40],[-43,27.75],[-20,27.75]],
            trace=np.c_[xs,interp(verts,xs)].tolist(),water=[[-84,26.5],[-20,26.5]],
            layers=[dict(**soil,bottom=[[-84,27],[-20,27]]),dict(c=0,phi=10,gamma=18.84,bottom=[[-84,26.5],[-20,26.5]]),soil])
    return hom,ac

def validate():
    rows=[]
    for n in [100,400]:
        for name,case,ref in zip(['ACADS 1(a)','ACADS 3(b)'],cases(n),[.986,1.277]):
            data=make(case); r=solve(*data); r.update(case=name,reference=ref,relative=r['F']/ref-1,max_u=float(max(data[6])))
            if name.endswith('1(a)'):
                x,z,_,W,c,phi,u,_=data; a=np.arctan2(-np.diff(z),np.diff(x)); b=np.diff(x)
                def eq(f):
                    return np.sum((c*b+(W-u*b)*np.tan(phi))/(np.cos(a)+np.sin(a)*np.tan(phi)/f))-f*np.sum(W*np.sin(a))
                r['Bishop']=brentq(eq,.2,3)
            rows.append(r)
    if not all(r['converged'] and abs(r['relative'])<=VALIDATION_TOL and abs(r.get('Bishop',r['F'])/r['F']-1)<=VALIDATION_TOL for r in rows):
        raise RuntimeError(rows)
    return rows

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--case'); ap.add_argument('--subdivide',type=int,default=1); a=ap.parse_args()
    if a.case:
        with open(a.case) as stream: result=solve(*make(json.load(stream),a.subdivide))
    else: result=validate()
    print(json.dumps(result,indent=2,allow_nan=False))
