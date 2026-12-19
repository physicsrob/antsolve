"""Independent integral of the radial Hessian, refinement checks and wall timings."""
import csv
from functools import lru_cache
import os
import sys
from time import perf_counter

import numpy as np
from scipy.special import roots_legendre

from interaction import Pair, evaluate, converged, PARAMETERS, panels as graded_panels


def unit(x):
    return np.asarray(x)/np.linalg.norm(x)


def fixtures():
    u, v = np.array([0.,0.,1.]), np.array([.6,0.,.8])
    S, T = .25, .19
    skew_u, skew_v = unit([2.,-1.,3.]), unit([1.,4.,2.])
    yield 'given', Pair([.09,.08,-.04],u,v,S,T,.01)
    # Near crossing at s=.037 and t=-.028.
    yield 'close_skew', Pair(-.037*skew_u-.028*skew_v+.001*unit(np.cross(skew_u,skew_v)),
                             skew_u,skew_v,S,T,.002)
    yield 'shared_tip', Pair(-S*skew_u-T*skew_v,skew_u,skew_v,S,T,.003)
    for name, theta in [('tilt_minus',-1e-5), ('parallel',0.), ('tilt_plus',1e-5)]:
        yield name, Pair([.011,.016,.021],u,[np.sin(theta),0.,np.cos(theta)],S,T,.004)
    yield 'antiparallel', Pair([.011,.016,.021],u,-u,S,T,.004)
    theta = 1e-5
    yield 'near_anti', Pair([.011,.016,.021],u,[np.sin(theta),0.,-np.cos(theta)],S,T,.004)
    yield 'coincident', Pair([0.,0.,0.],u,u,S,S,.006)
    yield 'long', Pair([.7,.6,-.2],skew_u,skew_v,2.2,2.7,.04)
    yield 'remote', Pair([7.,-3.,2.],skew_u,skew_v,S,T,.02)


@lru_cache(None)
def rule(n, extended):
    if not extended:
        return tuple(z.astype(float) for z in rule(n, True))
    x, w = roots_legendre(n)
    x = x.astype(np.longdouble)
    # Refine double seeds and recompute weights in the reference precision.
    for _ in range(3):
        prev, curr = np.ones_like(x), x
        for k in range(2,n+1):
            prev, curr = curr, ((2*k-1)*x*curr-(k-1)*prev)/k
        der = n*(prev-x*curr)/(1-x*x)
        x -= curr/der
    return x, 2/((1-x*x)*der**2)


def direct(pair, outer_panels, n, extended=False, transform=True):
    """Direct integration of cG + u.Hessian(G).v with independent shape derivatives."""
    dtype = np.longdouble if extended else np.float64
    d,u,v = [v.astype(dtype) for v in (pair.delta,pair.u,pair.v)]
    S,T,a = map(dtype,(pair.S,pair.T,pair.a))
    c = u @ v
    z,w = rule(n,extended)
    zs,ws = rule(12 if transform else n,extended)
    if outer_panels == 0:
        cuts = graded_panels(S, [(d-T*v,u,a),(d+T*v,u,a),(np.cross(d,v),np.cross(u,v),a)])
        half,mid = np.diff(cuts,axis=1)/2,cuts.mean(axis=1)[:,None]
        zs,ws = rule(n,extended)
    else:
        half = np.full((outer_panels,1),S/outer_panels,dtype=dtype)
        mid = S*((2*np.arange(outer_panels,dtype=dtype)+1)/outer_panels-1)[:,None]
    s = np.r_[(mid+half*zs).ravel(),-S,S]
    sw = np.r_[(half*ws).ravel(),0,0]
    axes = np.eye(3,dtype=dtype)
    total = np.zeros((13,3,3),np.clongdouble if extended else complex)
    for start in range(0,len(s),48):
        sl = slice(start,start+48)
        sx,weight = s[sl],sw[sl]
        pos = d+sx[:,None]*u
        if transform:
            p = (pos @ v)[:,None]
            b = np.sqrt(a*a+np.sum(np.cross(pos,v)**2,axis=1))[:,None]
            lo,hi = np.arcsinh((-T-p)/b),np.arcsinh((T-p)/b)
            half = (hi-lo)/2
            h = (lo+hi)/2+half*z
            t = p+b*np.sinh(h)
            tw = w*half*b*np.cosh(h)
        else:
            t = np.broadcast_to(z*T,(len(sx),len(z)))
            tw = np.broadcast_to(w*T,t.shape)
        t = np.column_stack((t,np.full(len(sx),-T),np.full(len(sx),T)))
        sep = pos[:,None,:]-t[:,:,None]*v
        r = np.sqrt(np.sum(sep**2,axis=2)+a*a)
        A,B = sep @ u, sep @ v
        e = np.exp(-1j*r)
        g = e/r
        h1 = -e*(1+1j*r)/r**3
        h2 = e*(3+3j*r-r*r)/r**5
        h3 = e*(-15-15j*r+6*r*r+1j*r**3)/r**7
        K = c*(g+h1)+A*B*h2
        radial = c*(h1+h2)+A*B*h3
        source = np.stack((np.ones_like(t),np.sin(t),-2*np.sin(t/2)**2),axis=-1)
        recv = np.stack((np.ones_like(sx),np.sin(sx),-2*np.sin(sx/2)**2),axis=-1)
        def integrate(kernel):
            line = np.einsum('ij,ijk->ik',kernel[:,:-2]*tw,source[:,:-2])
            return (recv*weight[:,None]).T @ line
        total[0] += integrate(K)
        total[5] += (recv*weight[:,None]).T @ np.sum(K[:,-2:,None]*source[:,-2:],axis=1)
        edge_weights = (weight == 0).astype(dtype)
        total[4] += (recv*edge_weights[:,None]).T @ np.einsum(
            'ij,ijk->ik',K[:,:-2]*tw,source[:,:-2])
        total[6] += integrate(a*radial)
        # Independent vector differentiation at fixed integration coordinates.
        for i,axis in enumerate(axes):
            grad = radial*sep[:,:,i]+h2*(u[i]*B+v[i]*A)
            total[1+i] += integrate(grad)
            for recv_rot in (True,False):
                du = np.cross(axis,u if recv_rot else v)
                other = v if recv_rot else u
                D = sep @ du
                rot = ((other @ du)*(g+h1)+D*h2*(B if recv_rot else A)
                       + (sx[:,None] if recv_rot else -t)*(
                           radial*D+h2*((u @ du)*B+(v @ du)*A)))
                total[(7 if recv_rot else 10)+i] += integrate(rot)
    return total


def packed(pair,n):
    m,j = evaluate(pair,n)
    return np.concatenate((m[None],j))


def timed(fn):
    times = []
    for _ in range(5):
        start = perf_counter()
        fn()
        times.append((perf_counter()-start)*1e3)
    return np.median(times)


def run(detail_file):
    summary = csv.writer(sys.stdout)
    summary.writerow(['pair','ref_panels','ref_t','ref_delta','graded_ref_delta','adaptive_order','val_abs',
                      'jac_abs','scaled','small_abs','max_est','semi_n','semi_ms','direct_method',
                      'direct_panels','direct_n','direct_ms','semi_score','direct_score'])
    details = csv.writer(detail_file)
    details.writerow(['case','quantity','m','n','real','imag','reference_real','reference_imag',
                      'abs_error','ref_change','graded_ref_change','refinement_change'])
    for name,q in fixtures():
        if os.getenv('PAIR') and name not in os.environ['PAIR'].split(','):
            continue
        # Increase both dimensions and verify the actual componentwise changes.
        panels = {'close_skew':48,'shared_tip':24,'coincident':24,'long':16}.get(name,12)
        n = 64
        old = direct(q,panels,n,True)
        for _ in range(6):
            panels *= 2
            n = min(240,n*3//2)
            ref = direct(q,panels,n,True)
            change = abs(ref-old)
            if np.max(change/(1+abs(ref))) < 3e-12:
                break
            old = ref
        else:
            raise ArithmeticError(f'unresolved direct reference for {name}')
        # Change the receiving mesh independently at a high fixed order.
        crosscheck = abs(direct(q,0,128,True)-ref)
        if np.max(crosscheck/(1+abs(ref))) > 1e-12:
            raise ArithmeticError(f'direct meshes disagree for {name}')
        m,j,est,order = converged(q)
        out = np.concatenate((m[None],j))
        err = abs(out-ref)
        for k,label in enumerate(('M',)+PARAMETERS):
            for i,jj in np.ndindex(3,3):
                val,truth = out[k,i,jj],ref[k,i,jj]
                details.writerow([name,label,i,jj,val.real,val.imag,str(truth.real),
                                  str(truth.imag),float(err[k,i,jj]),float(change[k,i,jj]),float(crosscheck[k,i,jj]),est[k,i,jj]])
        # Identical mixed componentwise accuracy requirement for both timed codes.
        def score(out):
            return float(np.max(np.abs(out-ref)/(1+abs(ref))))
        if score(out) > 2e-12:
            raise AssertionError(f'Galerkin discrepancy exceeds tolerance for {name}')
        choices = []
        for k in (6,8,10,12,16,20,24,32,48):
            error = score(packed(q,k))
            if error <= 1e-10:
                choices.append((timed(lambda:packed(q,k)),k,error))
                break
        semi,semi_order,es = min(choices)
        choices = []
        for mapped,configs in [(False,[(1,k) for k in (8,12,16,24,32,48,64,96,128,192,256)]),
                               (True,[(p,k) for p,k in ((1,12),(2,16),(4,24),(8,32),
                                                         (16,48),(32,64),(64,80),(128,112))]),
                               (True,[(0,k) for k in (8,12,16,24,32,48,64,80,112,144)])]:
            for p,nt in configs:
                error = score(direct(q,p,nt,transform=mapped))
                if error <= 1e-10:
                    choices.append((timed(lambda:direct(q,p,nt,transform=mapped)),
                                    ('graded_sinh' if p == 0 else 'sinh') if mapped else 'tensor',p,nt,error))
                    break
        ms,method,p,nt,ed = min(choices)
        small = err[abs(ref)<1e-8]
        summary.writerow([name,panels,n,float(change.max()),float(crosscheck.max()),order,float(err[0].max()),
                          float(err[1:].max()),score(out),float(small.max()) if small.size else '',
                          est.max(),semi_order,semi,method,p,nt,ms,es,ed])
        sys.stdout.flush()


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('entries', help='CSV output for the per-entry checks')
    args = parser.parse_args()
    with open(args.entries, 'w', newline='') as destination:
        run(destination)
