"""Compare deterministic outputs to local recordings. No writes or network.
Default runs only the quick suites; --full also reruns all slab instances and witness search.
Use --inputs to compare the hashes of local source drafts at the recorded paths.
"""
from pathlib import Path
import argparse
import json
import subprocess
import sys
import hashlib

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not use -O')
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    parser.add_argument('--inputs',action='store_true')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    def read(name):
        return json.loads((root/name).read_text(encoding='utf-8-sig'))
    if args.inputs:
        records=read('inputs.json')
        changed=[]
        for item in records:
            file=root.parents[2]/item['path'].replace(chr(92),'/')
            if not file.is_file() or hashlib.sha256(file.read_bytes()).hexdigest().upper()!=item['sha256']:
                changed.append(item['path'])
        print('inputs',len(records),'missing or different:',changed,flush=True)
    for script,log in [('density','density'),('local','local'),('rectangles','rectangles'),
                       ('verify','checks'),('witness','witness')]:
        if script in ('verify','witness') and not args.full: continue
        data=json.loads(subprocess.check_output([sys.executable,'-B',script+'.py'],cwd=root))
        assert data==read(log+'.json'),(script,data)
        print(script,'PASS',flush=True)
