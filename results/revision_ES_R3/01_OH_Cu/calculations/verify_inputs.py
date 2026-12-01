#!/usr/bin/env python3
import argparse, hashlib, json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--repo',required=True,type=Path);p.add_argument('--manifest',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
m=json.loads(a.manifest.read_text(encoding='utf-8-sig')); rows=[]
for f in m['files']:
    b=(a.repo/f['path']).read_bytes()
    sha1=hashlib.sha1(f'blob {len(b)}\0'.encode('ascii')+b).hexdigest()
    sha256=hashlib.sha256(b).hexdigest()
    ok=sha1==f['git_blob_sha1'] and ('sha256' not in f or sha256==f['sha256'])
    rows.append(dict(path=f['path'],size=len(b),git_blob_sha1=sha1,sha256=sha256,expected_git_blob_sha1=f['git_blob_sha1'],verified=ok))
    print(('PASS' if ok else 'FAIL'),f['path'],sha256,flush=True)
a.output.write_text(json.dumps(dict(repo=m['repo'],commit=m['commit'],files=rows),indent=2),encoding='utf-8')
if not all(r['verified'] for r in rows):raise SystemExit('INPUT_VERIFICATION_FAILED')
print('INPUT_VERIFICATION_PASS',flush=True)
