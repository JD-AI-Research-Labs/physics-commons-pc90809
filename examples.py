"""Supplementary finite checks. No random checks enter the proof."""
from itertools import combinations
import numpy as np

rng = np.random.default_rng(9548)
tol = 2.e-10


def isometry(rows, columns):
    z = rng.normal(size=(rows,columns))+1j*rng.normal(size=(rows,columns))
    return np.linalg.qr(z)[0]


def check(c, s):
    m, n = c.shape[:2]
    assert np.max(abs(np.einsum("iaja->ij",c)-np.eye(m))) < tol
    assert np.max(abs(c-c.transpose(2,3,0,1).conj())) < tol
    assert np.max(np.sum(abs(c)**2,axis=(1,2,3))) <= n+tol
    u = isometry(m*n, rng.integers(1,m*n+1))
    p = np.einsum('ij,kj->ik',u,u.conj()).reshape(c.shape)
    x = -2*np.einsum('iajb,jbia->ij',c,p).real
    assert np.max(np.sum(abs(x),axis=1)-2*abs(x.diagonal())) <= n-1+tol

    w = (c*s[:,None,None,None]*s[None,None,:,None]).reshape(m*n,m*n)
    eig, vec = np.linalg.eigh(w)
    products = sorted((a*b for a,b in combinations(s,2)),reverse=True)
    b = sum(a*d for a,d in combinations(s[:n],2))+(n-1)*sum(s[n:]**2)/2
    k0 = (m*(n-1)+1)//2
    assert -np.minimum(eig,0).sum() <= b+tol
    assert b <= sum(products[:k0])+tol
    if n == 2:
        for k in range(1,min(len(products),2*m)+1):
            # A reduced QR includes an orthonormal completion if needed.
            y = vec[:,:k].reshape(m,n*k)
            a = np.linalg.qr(y)[0]
            assert np.linalg.norm(y-a@(a.conj().T@y)) < tol
            t = np.linalg.svd(s[:,None]*a, compute_uv=False)
            assert max(t-s[:len(t)]) < tol
            assert -sum(eig[:k]) <= t[0]*t[1]+sum(t[2:]**2)/2+tol
            assert -sum(eig[:k]) <= s[0]*sum(s[1:k+1])+tol
    return -np.minimum(eig,0).sum()


def example(m,n):
    # Split an isometry into CP and completely copositive Kraus blocks.
    h = (m+n-1)//n
    a = isometry(2*h*n,m).T.reshape(m,2*h,n)
    c = (np.einsum("irp,jrq->ipjq",a[:,:h],a[:,:h].conj())
         + np.einsum("jrp,irq->ipjq",a[:,h:].conj(),a[:,h:]))
    s = np.sort(rng.random(m))[::-1]**rng.uniform(.1,6)
    if rng.random()<.25:
        s[rng.integers(1,m):] = 0
    if rng.random()<.2:
        s[:] = 1
    check(c,s)


def swaps(n,r):
    m = r*n
    c = np.zeros((m,n,m,n))
    for k in range(r):
        for i in range(n):
            for j in range(n):
                c[k*n+i,j,k*n+j,i] = 1.
    assert abs(check(c,np.ones(m)/np.sqrt(m))-(n-1)/2) < tol


if __name__ == "__main__":
    for n in (2,3,4):
        for m in range(n,11):
            for _ in range(50):
                example(m,n)
        for r in (1,2,3):
            swaps(n,r)
    print("1200 mixed-map checks and 9 direct sums of swaps passed.")
