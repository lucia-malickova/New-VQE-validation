#!/usr/bin/env python3
"""OH length audit using exact FCIDUMP and HF S/D/T pool, no circuit simulation.
Usage: python oh_length_audit.py --repo /path/to/New-VQE-validation
Uses the repository's spin_fci.py and exact input, no changes to repo.
"""
import argparse,sys,csv,json,hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,expm
from scipy.optimize import minimize

def run(repo,output):
    sys.path.insert(0,str(repo/'src'))
    from spin_fci import read_fcidump,pure_spin_hamiltonian,hf_determinant,excitation_specs_from_hf,excitation_generator
    f=repo/'benchmarks/oh/OH_STO3G_CAS7e5o.FCIDUMP'; data=read_fcidump(str(f));na=(data.nelec+data.ms2)//2;nb=data.nelec-na
    basis,H,U,Hd,Sp=pure_spin_hamiltonian(data,na,nb,.5)
    E0=np.linalg.eigvalsh(Hd)[0]; h=Hd-E0*np.eye(Hd.shape[0]);Hc=H-E0*np.eye(H.shape[0]); ref=np.zeros(len(basis));ref[list(basis).index(hf_determinant(data.norb,na,nb))]=1
    redref=U.T@ref; P=U@U.T
    specs=excitation_specs_from_hf(data.norb,na,nb,max_rank=3); parent=[excitation_generator(basis,*s).toarray() for s in specs];red=[U.T@a@U for a in parent]
    evecs=[eigh(1j*a) for a in red]
    def R(k,t):
        w,v=evecs[k];return ((v*np.exp(-1j*t*w))@v.conj().T).real
    def fit(sel,initial):
        def fg(theta):
            states=[redref]; mats=[]
            for k,t in zip(sel,theta):
                M=R(k,t);mats.append(M);states.append(M@states[-1])
            x=states[-1];y=h@x;grad=np.zeros(len(theta));f=x@y
            for i in reversed(range(len(theta))):
                grad[i]=2*y@(red[sel[i]]@states[i+1]);y=mats[i].T@y
            return f,grad
        return minimize(fg,initial,jac=True,method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-10,'maxiter':1000,'maxls':50})
    def eval_(sel,theta):
        x=redref.copy(); y=ref.copy(); Dseq=0
        for k,t in zip(sel,theta):
            r=R(k,t); new=r@x; b=expm(t*parent[k]);Dseq+=np.linalg.norm(b@(U@x)-U@new);x=new;y=b@y
        z=U@x; p=np.linalg.norm(P@y)**2;yp=P@y/np.sqrt(p)
        return dict(Eproj_mEh=1e3*x@h@x,Eparent_mEh=1e3*y@Hc@y,Epost_mEh=1e3*yp@Hc@yp,F_parent=abs(z@y)**2,pD=p,Fpost=abs(z@yp)**2,Dseq=Dseq,n_noninvariant=sum(np.linalg.norm((np.eye(len(basis))-P)@parent[k]@U)>1e-10 for k in sel),max_abs_theta=max(abs(theta),default=0.0))
    out=[];seq={}
    # Independent rerun, extend past original energy threshold; no repeats to match negative-control scheme.
    x=redref.copy();sel=[];theta=np.zeros(0)
    for step in range(1,min(40,len(red))+1):
        grads=np.array([abs(2*(h@x)@(a@x)) if k not in sel else -1 for k,a in enumerate(red)]);k=int(np.argmax(grads))
        if grads[k]<1e-10:break
        sel.append(k);res=fit(sel,np.r_[theta,0.]);theta=res.x
        x=redref.copy()
        for j,t in zip(sel,theta):x=R(j,t)@x
        d=eval_(sel,theta); row=dict(factors=step,success=bool(res.success),selected_pool_index=k,max_gradient_before=grads[k],**d);out.append(row);seq[str(step)]=dict(indices=sel.copy(),theta=theta.tolist());print(row,flush=True)
        if d['Eproj_mEh']<1e-7:break
    output.mkdir(parents=True,exist_ok=True)
    with (output/'oh_length_audit.csv').open('w') as f0:
        w=csv.DictWriter(f0,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
    (output/'oh_length_audit.json').write_text(json.dumps(dict(source_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),E_exact=E0,pool=len(red),sequences=seq),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--output',type=Path,default=Path('oh_length_results'));a=p.parse_args();run(a.repo.resolve(),a.output.resolve())
