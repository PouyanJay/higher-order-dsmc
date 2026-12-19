"""Repeat of case (B) zeta=0.5, theta=0.3 of outside_form.py with another seed and 32 runs."""
import numpy as np
from math import factorial
rng = np.random.default_rng(424242)
def traceless(P): return P - np.trace(P)/3.0*np.eye(3)
def stress(v):
    w = v - v.mean(axis=0); return traceless(w.T @ w/len(w))
def unit_sphere(n):
    z = rng.uniform(-1,1,n); ph = rng.uniform(0,2*np.pi,n); r = np.sqrt(1-z*z)
    return np.stack([r*np.cos(ph), r*np.sin(ph), z], axis=1)
def start(n): return (rng.exponential(1.0,size=(n,3))-1.0)*np.array([1.7,0.8,0.5])
def ratio(A1,A0): return float((A1*A0).sum()/(A0*A0).sum())
N=2_000_000; zeta=0.5; theta=0.3
b=np.array([2*np.exp(-zeta/2)-1]+[2*np.exp(-zeta/2)*(zeta/2)**r/factorial(r) for r in range(1,40)])
rs=[]
for _ in range(32):
    v=start(N); A0=stress(v); perm=rng.permutation(N)
    n_pairs=int(round((1-b[0])*N/2)); i,j=perm[:n_pairs],perm[n_pairs:2*n_pairs]
    r=rng.choice(np.arange(1,40),size=n_pairs,p=b[1:]/b[1:].sum())
    real=rng.random(n_pairs)>=theta**r; ii,jj=i[real],j[real]
    V=0.5*(v[ii]+v[jj]); ur=np.linalg.norm(v[ii]-v[jj],axis=1); sg=unit_sphere(len(ii))
    v[ii]=V+0.5*ur[:,None]*sg; v[jj]=V-0.5*ur[:,None]*sg
    rs.append(ratio(stress(v),A0))
rs=np.array(rs); mean,se=rs.mean(),rs.std(ddof=1)/np.sqrt(len(rs)); ex=np.exp(-(1-theta)*zeta/2)
print(f"zeta 0.5 theta 0.3: {mean:.5f} +- {se:.5f}, exact {ex:.5f}, {abs(mean-ex)/se:.2f} of its errors; Nanbu one round would leave {1-zeta*(1-theta)/2:.5f}")
