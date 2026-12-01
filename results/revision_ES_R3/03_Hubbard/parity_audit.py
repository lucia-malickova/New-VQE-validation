#!/usr/bin/env python3
"""Spatial inversion audit for the four-site open Hubbard chain, N=5, M_S=1/2.
Uses the submitted benchmark's spin_fci.py (archived snapshot) only for fermionic
signs, determinant sector, Hamiltonian construction and spin diagnostic. No spin projection.
Run: python parity_audit.py --output results
"""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[v]='1'
import argparse, csv, hashlib, itertools, json, platform, sys
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh, expm
from scipy.optimize import minimize
from spin_fci import (FCIDumpData, sector_hamiltonian, sector_determinants,
                      excitation_generator, apply_excitation, splus_matrix)

NORB=4; NA=3; NB=2; RATIOS=(1,2,4,8); TOL=1e-10

def run(out):
    out.mkdir(parents=True,exist_ok=False)
    basis=sector_determinants(NORB,NA,NB); dim=len(basis); idx={int(d):i for i,d in enumerate(basis)}; I=np.eye(dim)
    # Ordered occupied creation operators define the basis. Reflect each orbital,
    # then sort the reflected list; the permutation parity supplies the sign.
    def reflect(p): return (p//NORB)*NORB+NORB-1-p%NORB
    R=np.zeros((dim,dim))
    for col,d in enumerate(basis):
        image=[reflect(p) for p in range(2*NORB) if int(d)>>p&1]
        inv=sum(a>b for i,a in enumerate(image) for b in image[i+1:])
        R[idx[sum(1<<p for p in image)],col]=(-1.)**inv
    assert np.linalg.norm(R@R-I)<TOL and np.linalg.norm(R-R.T)<TOL
    h1=np.diag(-np.ones(NORB-1),1)+np.diag(-np.ones(NORB-1),-1)
    def H(u):
        eri=np.zeros((NORB,)*4)
        for j in range(NORB): eri[j,j,j,j]=u
        b,h=sector_hamiltonian(FCIDumpData(NORB,NA+NB,NA-NB,h1,eri,0.),NA,NB)
        assert np.array_equal(b,basis)
        # Cross-check direct hopping + on-site occupations, independent of Slater-Condon routine.
        direct=np.zeros_like(h)
        for col,d in enumerate(basis):
            d=int(d); direct[col,col]=u*sum((d>>j&1)*(d>>(NORB+j)&1) for j in range(NORB))
            for s in range(2):
                for j in range(NORB-1):
                    for a,b in ((j,j+1),(j+1,j)):
                        dd,sgn=apply_excitation(d,(s*NORB+a,),(s*NORB+b,))
                        if sgn: direct[idx[dd],col]-=sgn
        assert np.max(abs(direct-h))<TOL
        return h
    e0,v0=eigh(H(0)); assert e0[1]-e0[0]>TOL
    ref=v0[:,0]; ref*=np.sign(ref[np.argmax(abs(ref))]); parity=int(round(ref@R@ref))
    assert parity in (-1,1) and np.linalg.norm(R@ref-parity*ref)<TOL
    P=(I+parity*R)/2; Q=I-P
    w,v=eigh(R); V=v[:,abs(w-parity)<TOL]; assert np.linalg.norm(P-V@V.T)<TOL
    x0=V.T@ref
    # Spin-scalar site excitations E_ij=sum_sigma a^dagger_{i,sigma} a_{j,sigma}.
    # Include their one- and two-body anti-Hermitian products, retaining unique
    # nonzero matrices up to overall real scale. Normalize each Frobenius norm.
    E={}
    for i,j in itertools.product(range(NORB),repeat=2):
        mat=np.zeros((dim,dim))
        for col,det in enumerate(basis):
            for spin in range(2):
                dd,sign=apply_excitation(int(det),(spin*NORB+j,),(spin*NORB+i,))
                if sign: mat[idx[dd],col]+=sign
        E[(i,j)]=mat
    specs=[]; parents=[]
    candidates=[([i,j],m-m.T) for (i,j),m in E.items()]
    candidates += [([i,j,k,l],m@n-(m@n).T) for (i,j),m in E.items() for (k,l),n in E.items()]
    for label,A in candidates:
        norm=np.linalg.norm(A)
        if norm<TOL: continue
        A=A/norm
        if any(min(np.linalg.norm(A-a),np.linalg.norm(A+a))<TOL for a in parents): continue
        specs.append(label); parents.append(A)
    B=[(A+R@A@R)/2 for A in parents]; red=[V.T@A@V for A in parents]
    leaks=[float(np.linalg.norm(Q@A@P)) for A in parents]
    assert max(np.linalg.norm(A+A.T) for A in parents)<TOL
    assert max(np.linalg.norm(R@b-b@R) for b in B)<TOL
    assert max(np.linalg.norm(V.T@b@V-a) for b,a in zip(B,red))<TOL
    spectral=[eigh(1j*a) for a in red]
    def rot(k,t):
        w,v=spectral[k]; return ((v*np.exp(-1j*t*w))@v.conj().T).real
    _,_,Sp=splus_matrix(NORB,NA,NB)
    S2=(Sp.T@Sp).toarray()+.75*I
    spin_comm=max(np.linalg.norm(S2@a-a@S2) for a in parents)
    assert spin_comm<TOL
    assert abs(ref@S2@ref-.75)<TOL
    meta=dict(max_spin_commutator_F=float(spin_comm),pool_definition='spin-scalar E_ij and E_ij E_kl minus adjoints, normalized Frobenius, deduplicated up to sign', python=sys.version, numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform(), spin_fci_sha256=hashlib.sha256(Path(__file__).with_name('spin_fci.py').read_bytes()).hexdigest(), basis=basis.tolist(), reflection=R.tolist(), reference=ref.tolist(), reference_energy_t=float(e0[0]), reference_gap_t=float(e0[1]-e0[0]), target_parity=parity, full_dim=dim, parity_dim=V.shape[1], pool_size=len(specs), noninvariant_pool=sum(x>TOL for x in leaks), zero_projected_pool=sum(np.linalg.norm(a)<TOL for a in red), pool=[dict(index=k,spin_scalar_indices=label,leak_F=leaks[k]) for k,label in enumerate(specs)], settings=dict(ratios=RATIOS,repeat=False,max_factors=min(60,len(specs)),energy_tol_t=1e-9,gradient_selection_tol=1e-10,optimizer='L-BFGS-B',gtol=1e-10,ftol=1e-14,maxiter=1000,gradient_fd_step=1e-5))
    all_rows=[]; runs={}; checks=[]
    for u in RATIOS:
        h=H(u); assert np.linalg.norm(h@R-R@h)<TOL
        hd=V.T@h@V; e=eigh(hd,eigvals_only=True); E0=e[0]; hc=h-E0*I; hred=hd-E0*np.eye(V.shape[1]); other=eigh(v[:,abs(w+parity)<TOL].T@h@v[:,abs(w+parity)<TOL],eigvals_only=True)[0]
        assert abs(np.linalg.eigvalsh(h)[0]-E0)<TOL, 'target not global ground in fixed Ms'
        def fg(sel,theta):
            xs=[x0]; mats=[]
            for k,t in zip(sel,theta):
                m=rot(k,t); mats.append(m); xs.append(m@xs[-1])
            x=xs[-1]; y=hred@x; f=x@y; g=np.zeros(len(sel))
            for i in reversed(range(len(sel))):
                g[i]=2*y@(red[sel[i]]@xs[i+1]);y=mats[i].T@y
            return f,g
        def eval_(sel,theta):
            x=x0.copy(); y=ref.copy(); z=ref.copy(); D=0.; max_prefix=0.; max_leak=0.
            for k,t in zip(sel,theta):
                a=expm(t*parents[k]); b=expm(t*B[k]); xnew=expm(t*red[k])@x
                D+=np.linalg.norm(a@(V@x)-V@xnew); x=xnew; y=a@y; z=b@z
                max_prefix=max(max_prefix,np.linalg.norm(z-V@x)); max_leak=max(max_leak,np.linalg.norm(Q@z))
            xp=V@x; p=float(np.linalg.norm(P@y)**2); yp=P@y/np.sqrt(p) if p>1e-14 else np.full_like(y,np.nan)
            dist=float(np.linalg.norm(y-xp)); F=float(abs(xp@y)**2); bound=max(0.,1-D*D/2)**2
            vals=dict(projected_error_t=float(xp@hc@xp),parent_error_t=float(y@hc@y),post_error_t=float(yp@hc@yp),parent_fidelity=F,post_fidelity=float(abs(xp@yp)**2),parity_weight=p,positive_error_t=float(z@hc@z),positive_fidelity=float(abs(xp@z)**2),positive_parity_weight=float(np.linalg.norm(P@z)**2),positive_max_prefix_distance=float(max_prefix),positive_max_prefix_leak=float(max_leak),Dseq=float(D),fidelity_lower_bound=float(bound),distance=dist,selected_noninvariant=sum(leaks[k]>TOL for k in sel),parent_S2=float(y@S2@y),positive_S2=float(z@S2@z),projected_S2=float(xp@S2@xp),max_abs_theta=float(max(abs(theta),default=0.)))
            assert max(abs(np.linalg.norm(s)-1.) for s in (xp,y,z))<TOL
            assert dist<=D+TOL and F>=bound-TOL and p>=F-TOL and p>=max(0.,1-D*D)-TOL
            assert max(abs(y@S2@y-.75),abs(z@S2@z-.75),abs(xp@S2@xp-.75))<TOL
            assert max_prefix<TOL and max_leak<TOL and abs(vals['positive_error_t']-vals['projected_error_t'])<TOL
            assert abs(vals['projected_error_t']-fg(sel,theta)[0])<TOL
            return vals
        x=x0.copy(); sel=[]; theta=np.zeros(0); row=dict(U_over_t=u,factors=0,optimizer_success=True,selected_pool_index=-1,max_gradient_before=0.,**eval_(sel,theta)); all_rows.append(row); seq=[dict(indices=[],theta=[],row=row)]; stop='factor cap'
        for step in range(1,meta['settings']['max_factors']+1):
            gradients=[abs(2*(hred@x)@(a@x)) if k not in sel else -1. for k,a in enumerate(red)]
            # Stable tie break for equivalent reflected projected generators.
            mx=max(gradients); k=next(i for i,g in enumerate(gradients) if g>=mx-1e-12)
            if mx<1e-10: stop='gradient threshold'; break
            sel.append(k); opt=minimize(lambda t:fg(sel,t),np.r_[theta,0.],jac=True,method='L-BFGS-B',options=dict(ftol=1e-14,gtol=1e-10,maxiter=1000,maxls=50)); theta=opt.x
            x=x0.copy()
            for j,t in zip(sel,theta): x=rot(j,t)@x
            row=dict(U_over_t=u,factors=step,optimizer_success=bool(opt.success),selected_pool_index=k,max_gradient_before=float(mx),**eval_(sel,theta)); all_rows.append(row); seq.append(dict(indices=sel.copy(),theta=theta.tolist(),optimizer_message=str(opt.message),row=row))
            if row['projected_error_t']<1e-9: stop='energy threshold'; break
        # Deterministic directional finite-difference check away from stationary endpoint.
        t=theta+0.013*np.cos(np.arange(len(theta))); d=np.sin(np.arange(len(theta))+1.); d/=np.linalg.norm(d)
        fd=(fg(sel,t+1e-5*d)[0]-fg(sel,t-1e-5*d)[0])/2e-5; analytic=fg(sel,t)[1]@d; assert abs(fd-analytic)<1e-7
        assert all(s['row']['optimizer_success'] for s in seq)
        runs[str(u)]=dict(E_target_t=float(E0),E_other_parity_t=float(other),target_gap_t=float(e[1]-E0),stop=stop,sequence_history=seq)
        checks.append(dict(U_over_t=u,H_reflection_commutator=float(np.linalg.norm(h@R-R@h)),gradient_fd_error=float(abs(fd-analytic))))
        print('FINAL',row,'stop',stop,flush=True)
    (out/'protocol.json').write_text(json.dumps(meta,indent=2,default=lambda v:v.item())+'\n'); (out/'trajectories.json').write_text(json.dumps(runs,indent=2,default=lambda v:v.item())+'\n');(out/'checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    with (out/'prefixes.csv').open('w',newline='') as f:
        cw=csv.DictWriter(f,fieldnames=list(all_rows[0]));cw.writeheader();cw.writerows(all_rows)
    with (out/'endpoints.csv').open('w',newline='') as f:
        cw=csv.DictWriter(f,fieldnames=list(all_rows[0]));cw.writeheader();cw.writerows([r['sequence_history'][-1]['row'] for r in runs.values()])
    print('PARITY_AUDIT_PASS')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);run(p.parse_args().output)
