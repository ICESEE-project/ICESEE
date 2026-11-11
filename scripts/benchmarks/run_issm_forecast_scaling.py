"""F0 environment inventory. Does not launch MATLAB/ISSM or touch simulation data.

Run on the actual compute allocation before designing a native integration.
This reports missing evidence explicitly; it is not a forecast benchmark result.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess


def command(args):
    try:
        p = subprocess.run(args, capture_output=True, text=True, timeout=10)
        return dict(returncode=p.returncode, stdout=p.stdout.strip(), stderr=p.stderr.strip())
    except (OSError, subprocess.TimeoutExpired) as e:
        return dict(error=str(e))


def inventory(path):
    executables={name: shutil.which(name) for name in ('matlab','issm.exe','mpiexec','darshan-parser')}
    pins={}
    for name, binary in executables.items():
        if binary:
            digest=hashlib.sha256()
            with open(binary,'rb') as f:
                for block in iter(lambda:f.read(1024*1024),b''): digest.update(block)
            pins[name]=dict(path=str(Path(binary).resolve()),sha256=digest.hexdigest())
    return dict(scope='F0 inventory only; no PDE/phase/memory/I/O benchmark performed',
                python=platform.python_version(),host=platform.node(),
                issm_dir=os.environ.get('ISSM_DIR'), executable_pins=pins,
                missing=[name for name,p in executables.items() if not p],
                mpi=command([executables['mpiexec'],'--version']) if executables['mpiexec'] else None,
                filesystem=command(['findmnt','-T',str(Path(path).resolve()),'-J','-o','TARGET,SOURCE,FSTYPE,OPTIONS']),
                filesystem_tuning_applied=False,
                unmeasured=['installed ISSM source/build/MPI ABI','MATLAB release/license',
                            'solver phase times','simultaneous process-tree PSS/node cgroup peak',
                            'filesystem metadata operations and byte traffic',
                            'same realized prior and dt=0.2 performance baseline'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--working-path',default='.')
    args=parser.parse_args()
    print(json.dumps(inventory(args.working_path),indent=2))
