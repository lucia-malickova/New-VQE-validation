#!/usr/bin/env python3
import csv, json, sys
from pathlib import Path
root=Path(sys.argv[1]); rows=list(csv.DictReader((root/'oh_length_audit.csv').open())); r=next((r for r in rows if int(r['factors'])==5),None)
if r is None:raise SystemExit('OH_5_FACTOR_RESULT_MISSING')
expected={'Eproj_mEh':(1.05508,0.005),'Eparent_mEh':(1.93276,0.005),'F_parent':(0.999229332,5e-6),'Dseq':(0.066661,5e-4)}
checks={k:dict(actual=float(r[k]),reference=v,tolerance=tol,passed=abs(float(r[k])-v)<=tol) for k,(v,tol) in expected.items()}
result=dict(five_factor_checks=checks,final_factors=int(rows[-1]['factors']),final_projected_error_mEh=float(rows[-1]['Eproj_mEh']),final_parent_fidelity=float(rows[-1]['F_parent']))
result['five_factor_reproduced']=all(c['passed'] for c in checks.values())
(root/'oh_check.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2),flush=True)
if not result['five_factor_reproduced']:raise SystemExit('OH_REPRODUCTION_REVIEW_REQUIRED')
print('OH_REPRODUCTION_PASS',flush=True)
if abs(result['final_projected_error_mEh'])>1e-6:print('OH_EXTENSION_REVIEW_REQUIRED: terminal projected state not numerically exact',flush=True)
