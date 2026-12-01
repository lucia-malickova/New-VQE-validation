import argparse, hashlib, json, sys, platform, os
from pathlib import Path
import numpy as np, scipy
from scipy.optimize import minimize
from scipy.sparse.linalg import expm_multiply
p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--endpoints',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();repo=a.repo.resolve();a.output.mkdir(parents=True,exist_ok=False)
sys.path.insert(0,str(repo/'src/revision_v9'))
from fixed_parent_fullspace_reopt_v9 import setup,apply_rot,apply_A
f=repo/'data/18q/active.FCIDUMP';ck=repo/'results/revision_v6/cu/canonical_projected_121_checkpoint_compact.json';digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert digest(f)=='4fe2f74860c4a7b1af7e677f62f4d59a1571c2758ff427ba8627607dcd8c8536';assert digest(ck)=='57eda77bb097dbf14c93f955d2b46c5ea132e816d62f3beca5d89cdc096ad2f5'
basis,H,U,Sp,mats,rots,ref,th0,ED,exactD,proj=setup(f,ck)
H=H.real-ED*np.eye(len(basis));P=(U@U.conj().T).real;Q=np.eye(len(basis))-P;ref=ref.real;proj=proj.real;n=len(th0)
def exact_eval(theta,order):
    y=ref.astype(complex)
    for t,i in zip(theta,order):y=expm_multiply(float(t)*mats[i],y)
    z=P@y;p=float(np.vdot(z,z).real)
    return dict(error_mEh=float(1000*np.vdot(y,H@y).real),pD=p,F=float(abs(proj@y)**2),post_error_mEh=float(1000*np.vdot(z,H@z).real/p),S2=float(.75+np.linalg.norm(Sp@y)**2),norm=float(np.vdot(y,y).real))
def fg(theta,order):
    rr=[rots[i] for i in order];states=[ref]
    for t,r in zip(theta,rr):states.append(apply_rot(states[-1],r,float(t)))
    y=states[-1];h=H@y;q=Q@y;w=np.stack([h,q],axis=1);grad=np.zeros((2,n))
    for i in reversed(range(n)):
        grad[:,i]=2*w.T@apply_A(states[i+1],rr[i]);w=np.column_stack([apply_rot(w[:,j],rr[i],-float(theta[i])) for j in range(2)])
    return float(y@h),float(y@q),grad[0],grad[1]
def diagnostics(theta,order,target):
    E,q,dE,dq=fg(theta,order);g=q-(1-target);lam=max(0.,-dE@dq/(dq@dq)) if dq@dq>1e-30 else 0.
    return dict(violation=max(g,0.),stationarity=float(np.linalg.norm(dE+lam*dq,np.inf)),complementarity=float(abs(lam*g)),estimated_multiplier=float(lam))
rows=json.loads(a.endpoints.read_text());verified=[]
for i,r in enumerate(rows):
    t=np.array(r['theta']);order=np.array(r['order_indices']);assert sorted(order)==list(range(n))
    x=exact_eval(t,order);diff={k:abs(x[k]-r[k]) for k in x};assert all(diff[k]<(1e-5 if 'mEh' in k else 1e-9) for k in x),diff
    row=dict(index=i,method=r['method'],start=r['start'],order=r['order'],target_pD=r['target_pD'],reported_success=r['success'],reported_feasible=r['feasible'],**x,**diagnostics(t,order,r['target_pD']),max_diffs=diff);verified.append(row);print('VERIFY',i,r['method'],r['order'],x['error_mEh'],x['pD'],row['stationarity'],flush=True)
base=dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,threads=os.environ.get('OPENBLAS_NUM_THREADS'),source_endpoints_sha256=digest(a.endpoints),source_fcidump_sha256=digest(f),source_checkpoint_sha256=digest(ck),dimension=len(basis),doublet_dimension=U.shape[1],projected_error_mEh=float(1000*proj@H@proj),archived_endpoints_verified=verified)
(a.output/'verification.json').write_text(json.dumps(base,indent=2));print('PROJECTED',base['projected_error_mEh'],flush=True)
new=[]
for label in ['reverse','shuffle']:
    r=min([r for r in rows if r['order']==label and r['success'] and r['feasible']],key=lambda r:r['error_mEh']);order=np.array(r['order_indices']);start=np.array(r['theta']);target=.9999;qmax=1-target;cache=[None,None]
    def cached(t):
        if cache[0] is None or not np.array_equal(t,cache[0]):cache[:]=[t.copy(),fg(t,order)]
        return cache[1]
    res=minimize(lambda t:(cached(t)[0],cached(t)[2]),start,jac=True,method='SLSQP',constraints=[dict(type='ineq',fun=lambda t:qmax-cached(t)[1],jac=lambda t:-cached(t)[3])],options=dict(maxiter=1000,ftol=1e-12))
    x=exact_eval(res.x,order);diag=diagnostics(res.x,order,target);row=dict(order=label,target_pD=target,method='SLSQP',start='warm_best_0.999',source_method=r['method'],source_start=r['start'],success=bool(res.success),feasible=bool(x['pD']>=target-1e-9),status=str(res.message),iterations=int(res.nit),**x,**diag,theta=res.x.tolist(),order_indices=order.tolist());new.append(row);print('TIGHTER',{k:v for k,v in row.items() if k not in ('theta','order_indices')},flush=True);(a.output/'tightened_order_endpoints.json').write_text(json.dumps(new,indent=2))
