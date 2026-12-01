"""Matched-angle audit of normalized top-K determinant truncation.
Run using archived Cu follow-up inputs; no new optimization or SWCS reproduction.
"""
import argparse, hashlib, json, csv, os, sys, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.sparse.linalg import expm_multiply
p=argparse.ArgumentParser()
p.add_argument('--repo',type=Path,required=True)
p.add_argument('--endpoints',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args(); a.output.mkdir(parents=True,exist_ok=True)
repo=a.repo.resolve(); sys.path.insert(0,str(repo/'src/revision_v9'))
from fixed_parent_fullspace_reopt_v9 import setup,apply_rot
f=repo/'data/18q/active.FCIDUMP'; ck=repo/'results/revision_v6/cu/canonical_projected_121_checkpoint_compact.json'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(f)=='4fe2f74860c4a7b1af7e677f62f4d59a1571c2758ff427ba8627607dcd8c8536'
assert sha(ck)=='57eda77bb097dbf14c93f955d2b46c5ea132e816d62f3beca5d89cdc096ad2f5'
basis,H,U,Sp,mats,rots,ref,th0,ED,exactD,proj=setup(f,ck)
H=H.real-ED*np.eye(len(basis)); ref=ref.real; P=(U@U.conj().T).real
rows=json.loads(a.endpoints.read_text()); r=next(x for x in rows if x['order']=='shuffle' and x['target_pD']==.9999 and x['success'] and x['feasible'])
theta=np.asarray(r['theta']); order=np.asarray(r['order_indices']); assert sorted(order)==list(range(len(theta)))
n=len(basis); exact=[ref]
for t,i in zip(theta,order):
    y=expm_multiply(t*mats[i],exact[-1]).real
    assert np.linalg.norm(y-apply_rot(exact[-1],rots[i],float(t)))<1e-12
    exact.append(y)
E=lambda x:float(1000*np.vdot(x,H@x).real)
assert abs(E(exact[-1])-r['error_mEh'])<1e-7
assert abs(np.linalg.norm(P@exact[-1])**2-r['pD'])<1e-10
assert abs(abs(proj@exact[-1])**2-r['F'])<1e-10
summary=[]; traces=[]
for K in [16,32,64,128,256,n]:
    x=ref.copy(); D=0.; max_defect=0.; max_distance_slack=0.; max_local_check=0.
    for k,(t,i) in enumerate(zip(theta,order),1):
        z=expm_multiply(t*mats[i],x).real
        # Stable tie breaking by ascending determinant index.  Compute lost mass
        # directly, avoiding cancellation in 1-w at very small discarded weights.
        ids=np.argsort(-np.abs(z),kind='stable'); keep=ids[:K]; discard=ids[K:]
        w=float(np.vdot(z[keep],z[keep]).real); q=float(np.vdot(z[discard],z[discard]).real)
        assert abs(w+q-1)<1e-12 and w>0
        y=np.zeros(n); y[keep]=z[keep]/np.sqrt(w)
        d=float(np.sqrt(2*q/(1+np.sqrt(w))))
        delta=float(np.linalg.norm(z-y)); max_local_check=max(max_local_check,abs(delta-d)); D+=d
        dist=float(np.linalg.norm(exact[k]-y)); F=float(abs(np.vdot(exact[k],y))**2); fmin=max(0.,1-D**2/2)**2
        assert dist<=D+1e-12 and F+1e-12>=fmin
        max_defect=max(max_defect,abs(np.linalg.norm(y)-1)); max_distance_slack=max(max_distance_slack,dist-D)
        traces.append(dict(K=K,k=k,discarded_mass=q,local_distance=d,budget=D,actual_distance=dist,fidelity=F,fidelity_lower_bound=fmin))
        x=y
    summary.append(dict(K=K,dimension=n,factors=len(theta),E_truncated_mEh=E(x),E_exact_mEh=E(exact[-1]),F=F,D=D,F_lower=fmin,max_local_identity_error=max_local_check,max_norm_error=max_defect,max_distance_bound_violation=max_distance_slack))
    print(summary[-1],flush=True)
for name,data in [('summary',summary),('prefixes',traces)]:
    with (a.output/(name+'.csv')).open('w',newline='') as out:
        wr=csv.DictWriter(out,fieldnames=data[0]);wr.writeheader();wr.writerows(data)
(a.output/'metadata.json').write_text(json.dumps(dict(source_FCIDUMP_sha256=sha(f),source_checkpoint_sha256=sha(ck),source_endpoints_sha256=sha(a.endpoints),python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),order_indices=order.tolist(),theta=theta.tolist(),full_space_energy_mEh=E(exact[-1]),reference_Eh=ED,description='Frozen best shuffled pD>=0.9999 Cu endpoint; only propagation changes. Top-K truncation of normalized state after each exact parent exponential; not reoptimization or reproduction of Mullinax et al.'),indent=2))
