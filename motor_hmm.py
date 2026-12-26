"""Numerical kernels loaded only for an actual analysis."""
import numpy as np
from numba import njit


@njit(cache=True, nogil=True)
def hmm_forward(E, retention, w):
    n,k,_=E.shape
    a=np.zeros((k,k)); ll=0.0
    # Compute both marginals before overwriting the previous state. Reuse
    # the buffers across all loci and release the GIL during each fit.
    r=np.empty(k); c=np.empty(k)
    for t in range(n):
        r.fill(0.0); c.fill(0.0)
        for i in range(k):
            for j in range(k):
                r[i]+=a[i,j]
                c[j]+=a[i,j]
        x=retention[t]; y=1-x
        total=0.0
        for i in range(k):
            for j in range(k):
                prior=w[i]*w[j] if t==0 else x*x*a[i,j]+x*y*(r[i]*w[j]+w[i]*c[j])+y*y*w[i]*w[j]
                a[i,j]=prior*E[t,i,j]; total+=a[i,j]
        if total<=0 or not np.isfinite(total):
            return -1e300
        ll+=np.log(total)
        for i in range(k):
            for j in range(k):
                a[i,j]/=total
    return ll

@njit(cache=True)
def hmm_posterior_context(E, retention, w):
    n,k,_=E.shape
    hist=np.empty((n,k,k)); scales=np.empty(n); a=np.zeros((k,k))
    for t in range(n):
        r=a.sum(axis=1); c=a.sum(axis=0)
        x=retention[t]; y=1-x
        b=np.empty((k,k)); total=0.0
        for i in range(k):
            for j in range(k):
                prior=w[i]*w[j] if t==0 else x*x*a[i,j]+x*y*(r[i]*w[j]+w[i]*c[j])+y*y*w[i]*w[j]
                b[i,j]=prior*E[t,i,j]; total+=b[i,j]
        a=b/total; scales[t]=total; hist[t]=a
    b=np.ones((k,k)); q=np.empty((n,k))
    for t in range(n-1,-1,-1):
        post=hist[t]*b; post/=post.sum(); q[t]=post.sum(axis=1)
        # Reuse the forward buffer for the predictive state distribution.
        # E is strictly positive for smoothed allele frequencies.
        predictive=post/np.maximum(E[t],1e-300)
        hist[t]=predictive/predictive.sum()
        if t==0:
            break
        v=b*E[t]/scales[t]
        r=v@w; c=w@v; total=w@v@w
        x=retention[t]; y=1-x
        for i in range(k):
            for j in range(k):
                b[i,j]=x*x*v[i,j]+x*y*(r[i]+c[j])+y*y*total
    return q,hist

@njit(cache=True)
def hmm_posterior(E, retention, w):
    q,_=hmm_posterior_context(E,retention,w)
    return q
