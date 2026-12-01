#!/usr/bin/env python3
"""Fixed-Cu sequence: SLSQP vs augmented Lagrangian/L-BFGS-B, warm starts and optional order test.
Run outside repo: python cu_optimizer_audit.py --repo <clone> --output <new_directory> [--order-test]
Uses exact repository checkpoint and spin_fci (via the archived v9 setup). Never writes to repo.
Every endpoint, including failures, is saved. No global-optimality claim.
"""
import argparse, csv, hashlib, json, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

EXPECTED_FCIDUMP='4fe2f74860c4a7b1af7e677f62f4d59a1571c2758ff427ba8627607dcd8c8536'

def main(repo,out,order_test=False):
    out.mkdir(parents=True,exist_ok=False)
    sys.path.insert(0,str(repo/'src/revision_v9'))
    from fixed_parent_fullspace_reopt_v9 import setup,apply_rot,apply_A
    f=repo/'data/18q/active.FCIDUMP'; ck=repo/'results/revision_v6/cu/canonical_projected_121_checkpoint_compact.json'
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    assert digest(f)==EXPECTED_FCIDUMP, 'Canonical FCIDUMP hash mismatch'
    basis,H,U,Sp,mats,rots,ref,th0,ED,exactD,proj=setup(f,ck)
    H=np.asarray(H.real)-ED*np.eye(len(basis));P=(U@U.conj().T).real;Q=np.eye(len(basis))-P;ref=ref.real;proj=proj.real
    n=len(th0); assert n==121 and abs(ED+2518.989067369946)<1e-8
    def evaluate(theta,order,grad=True):
        states=[ref]; rr=[rots[i] for i in order]
        for t,r in zip(theta,rr): states.append(apply_rot(states[-1],r,float(t)))
        x=states[-1]; hx=H@x; qx=Q@x; px=P@x; E=x@hx; q=x@qx;F=(proj@x)**2
        if not grad:
            p=1-q;return dict(error_mEh=1000*E,pD=p,F=F,post_error_mEh=1000*(px@H@px)/p,S2=.75+np.linalg.norm(Sp@x)**2,norm=x@x)
        w=np.stack([hx,qx],axis=1);g=np.zeros((2,n))
        for i in reversed(range(n)):
            g[:,i]=2*w.T@apply_A(states[i+1],rr[i]);w=np.column_stack([apply_rot(w[:,j],rr[i],-float(theta[i])) for j in range(2)])
        return E,q,g[0],g[1]
    # Validate exact archive reconstruction before optimization.
    ident=np.arange(n); raw=evaluate(th0,ident,False);assert abs(raw['error_mEh']-464.729675)<1e-3 and abs(raw['F']-.0734304134)<1e-6,raw
    rng=np.random.default_rng(9272026);v=rng.normal(size=n);v/=np.linalg.norm(v);t=rng.normal(0,.05,n);f0,q0,ge,gq=evaluate(t,ident)
    ep,qp,*_=evaluate(t+1e-5*v,ident);em,qm,*_=evaluate(t-1e-5*v,ident)
    fd_error=max(abs((ep-em)/2e-5-ge@v),abs((qp-qm)/2e-5-gq@v));assert fd_error<1e-7,fd_error
    rows=[];details=[]
    (out/'preflight.json').write_text(json.dumps(dict(FCIDUMP_sha256=digest(f),checkpoint_sha256=digest(ck),E_D=ED,raw=raw,gradient_directional_error=fd_error),indent=2))
    def save(method,label,target,order,theta,success,status,nit,trace):
        x=evaluate(theta,order,False); row=dict(method=method,start=label,target_pD=target,order='original' if np.array_equal(order,ident) else label.split(':')[0],success=bool(success),feasible=bool(x['pD']>=target-1e-9),status=str(status),iterations=int(nit),**x)
        rows.append(row);details.append(dict(**row,theta=theta.tolist(),order_indices=order.tolist(),trace=trace)); print(row,flush=True)
        (out/'endpoints.json').write_text(json.dumps(details,indent=2));
        with (out/'endpoints.csv').open('w') as fh:
            w=csv.DictWriter(fh,fieldnames=list(row));w.writeheader();w.writerows(rows)
        return theta.copy(),row
    def slsqp(label,start,target,order=ident):
        print(f"START SLSQP: {label}, pD >= {target}",flush=True)
        qmax=1-target; cache=[None,None]
        def fg(t):
            if cache[0] is None or not np.array_equal(t,cache[0]): cache[:]=[t.copy(),evaluate(t,order)]
            return cache[1]
        res=minimize(lambda t:(fg(t)[0],fg(t)[2]),start,jac=True,method='SLSQP',constraints=[dict(type='ineq',fun=lambda t:qmax-fg(t)[1],jac=lambda t:-fg(t)[3])],options=dict(maxiter=1000,ftol=1e-12))
        return save('SLSQP',label,target,order,res.x,res.success,res.message,res.nit,[])
    def augmented(label,start,target,order=ident):
        # Powell-Hestenes-Rockafellar inequality augmented Lagrangian.
        # Minimize E + ([max(0,lambda+rho*g)]^2-lambda^2)/(2*rho), g=q-qmax.
        print(f"START AL-LBFGSB: {label}, pD >= {target}",flush=True)
        qmax=1-target; x=start.copy(); lam=0.;rho=10.;tr=[];nit=0;prev=np.inf
        for outer in range(12):
            def obj(t):
                E,q,dE,dq=evaluate(t,order);g=q-qmax; z=max(0.,lam+rho*g);return E+(z*z-lam*lam)/(2*rho),dE+z*dq
            res=minimize(obj,x,jac=True,method='L-BFGS-B',options=dict(maxiter=1000,ftol=1e-14,gtol=1e-8,maxls=50,maxcor=30));x=res.x;nit+=res.nit
            E,q,dE,dq=evaluate(x,order);g=q-qmax;lam=max(0.,lam+rho*g);stat=np.linalg.norm(dE+lam*dq,np.inf); comp=abs(lam*g)
            tr.append(dict(outer=outer,rho=rho,lambda_=lam,error_mEh=1000*E,pD=1-q,violation=max(g,0.),stationarity=stat,complementarity=comp,inner_success=bool(res.success),inner_iterations=int(res.nit)))
            print(f"  AL outer={outer+1}/12: error={1000*E:.8f} mEh, pD={1-q:.12f}, stationarity={stat:.3e}, inner_iterations={res.nit}",flush=True)
            if g<=1e-9 and stat<1e-6 and comp<1e-7:break
            if max(g,0)>0.25*prev:rho*=5
            prev=max(g,0.)
        good=g<=1e-9 and stat<1e-6 and comp<1e-7
        return save('AL-LBFGSB',label,target,order,x,good,'KKT tolerance' if good else 'outer/inner termination; inspect diagnostics',nit,tr)
    starts={'zero':np.zeros(n),'projected':th0.copy(),'perturbed_zero':rng.normal(0,.05,n)}
    for label,x in starts.items():slsqp(label,x,.999)
    for label,x in starts.items():augmented(label,x,.999)
    feasible=[x for x in details if x['target_pD']==.999 and x['feasible'] and x['success']]
    if not feasible: raise RuntimeError('No verified feasible converged endpoint; inspect saved outputs')
    best=min(feasible,key=lambda r:r['error_mEh']);warm=np.array(best['theta']);slsqp('warm_best_0.999',warm,.9999);augmented('warm_best_0.999',warm,.9999)
    slsqp('zero',np.zeros(n),.9999)
    if order_test:
        # Same labels/length, reverse and fixed-seed permutations; no new pool operators.
        # Use same zero and random starts, not a claim of equal global search coverage.
        for label,order in [('reverse',ident[::-1].copy()),('shuffle',rng.permutation(n))]:
            slsqp(label+':zero',np.zeros(n),.999,order);augmented(label+':perturbed_zero',starts['perturbed_zero'][order],.999,order)
    print('COMPLETE; compare only feasible endpoints, report all starts and status.',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--repo',required=True,type=Path);p.add_argument('--output',required=True,type=Path);p.add_argument('--order-test',action='store_true');a=p.parse_args();main(a.repo.resolve(),a.output.resolve(),a.order_test)
