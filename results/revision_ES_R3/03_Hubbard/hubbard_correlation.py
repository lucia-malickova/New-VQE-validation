#!/usr/bin/env python3
"""Exact ground-state diagnostics for the submitted Hubbard model, t=1.
The natural spin-orbital occupation idempotency defect vanishes for a Slater determinant.
This is a correlation diagnostic, not a causal decomposition of transfer errors.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import argparse, csv, numpy as np
from spin_fci import FCIDumpData,sector_hamiltonian,splus_matrix,apply_excitation
from pathlib import Path
from scipy.linalg import eigh
n=4;na=3;nb=2;h1=np.diag(-np.ones(3),1)+np.diag(-np.ones(3),-1)
def H(u):
    eri=np.zeros((n,)*4)
    for i in range(n):eri[i,i,i,i]=u
    return sector_hamiltonian(FCIDumpData(n,na+nb,na-nb,h1,eri,0.),na,nb)
basis,h=H(0);ref=eigh(h)[1][:,0];idx={int(d):i for i,d in enumerate(basis)};_,_,sp=splus_matrix(n,na,nb);rows=[]
for u in (0,1,2,4,8):
    b,h=H(u); assert np.array_equal(b,basis)
    e,v=eigh(h);psi=v[:,0];assert e[1]-e[0]>1e-10
    s2=.75+np.linalg.norm(sp@psi)**2;assert abs(s2-.75)<1e-10
    gamma=np.zeros((2*n,2*n))
    for p in range(2*n):
        for q in range(2*n):
            if p//n!=q//n: continue
            for col,d in enumerate(basis):
                dd,sgn=apply_excitation(int(d),(q,),(p,))
                if sgn:gamma[p,q]+=psi[idx[dd]]*psi[col]*sgn
    occ=np.linalg.eigvalsh(gamma)
    assert np.max(abs(gamma-gamma.T))<1e-10 and abs(occ.sum()-5)<1e-10 and min(occ)>-1e-10 and max(occ)<1+1e-10
    doublon=sum(psi[k]**2*sum((int(d)>>j&1)*(int(d)>>(n+j)&1) for j in range(n)) for k,d in enumerate(basis))
    rows.append(dict(U_over_t=u,E_exact_t=e[0],S2=s2,ground_state_gap_t=e[1]-e[0],F_noninteracting=abs(ref@psi)**2,Tr_gamma_minus_gamma2=sum(occ*(1-occ)),double_occupancy=doublon,occupations=';'.join(f'{a:.12g}' for a in occ)))
    print(rows[-1])
parser=argparse.ArgumentParser(); parser.add_argument('--output',type=Path,required=True); args=parser.parse_args()
args.output.parent.mkdir(parents=True,exist_ok=True)
with args.output.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
