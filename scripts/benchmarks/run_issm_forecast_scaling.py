"""Inventory ISSM or measure a real command inside its compute allocation.

The measured command runs on the compute node. On Slurm, process samples and
memory cover the job's cgroup, including solver steps that are not descendants
of the controller process. Application phase timings are attached when
available. Filesystem metadata counts require a separate tracing tool.
"""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import threading
import time


def command(args):
    try:
        p = subprocess.run(args, capture_output=True, text=True, timeout=10)
        return dict(returncode=p.returncode, stdout=p.stdout.strip(), stderr=p.stderr.strip())
    except (OSError, subprocess.TimeoutExpired) as e:
        return dict(error=str(e))


def inventory(path):
    executables={name: shutil.which(name) for name in ('matlab','issm.exe','mpiexec','darshan-parser')}
    if not executables['issm.exe'] and os.environ.get('ISSM_DIR'):
        candidate=Path(os.environ['ISSM_DIR'])/'bin'/'issm.exe'
        if candidate.is_file(): executables['issm.exe']=str(candidate)
    pins={}
    for name, binary in executables.items():
        if binary:
            digest=hashlib.sha256()
            with open(binary,'rb') as f:
                for block in iter(lambda:f.read(1024*1024),b''): digest.update(block)
            pins[name]=dict(path=str(Path(binary).resolve()),sha256=digest.hexdigest())
    return dict(scope='F0 inventory; see measured_command for actual run evidence',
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


def _file_totals(root):
    count=size=0
    for base,_,names in os.walk(root):
        for name in names:
            path=os.path.join(base,name)
            try:
                if not os.path.islink(path):
                    count+=1
                    size+=os.stat(path).st_size
            except OSError:
                pass
    return dict(files=count,bytes=size)


def _cgroup_scope():
    try:
        for line in Path('/proc/self/cgroup').read_text().splitlines():
            _,controllers,group=line.split(':',2)
            if not controllers:
                task_dir=Path('/sys/fs/cgroup')/group.lstrip('/')
            elif 'memory' in controllers.split(','):
                task_dir=Path('/sys/fs/cgroup/memory')/group.lstrip('/')
            else:
                continue
            step_dir=next((parent for parent in (task_dir, *task_dir.parents)
                           if parent.name.startswith('step_')),None)
            job_dir=step_dir.parent if step_dir and os.environ.get('SLURM_JOB_ID') else None
            memory_name='memory.current' if not controllers else 'memory.usage_in_bytes'
            memory_file=(job_dir or task_dir)/memory_name
            if memory_file.is_file(): return memory_file,job_dir
    except (OSError,ValueError):
        pass
    return None,None


def _cgroup_processes(scope):
    if scope is None:
        return set()
    found=set()
    for base,_,files in os.walk(scope):
        if 'cgroup.procs' not in files:
            continue
        try:
            found.update(int(value) for value in
                         (Path(base)/'cgroup.procs').read_text().split())
        except (OSError,ValueError):
            pass
    return found


def _descendants(pid):
    found=set()
    pending=[pid]
    while pending:
        current=pending.pop()
        if current in found: continue
        found.add(current)
        try:
            pending.extend(int(value) for value in
                Path(f'/proc/{current}/task/{current}/children').read_text().split())
        except (OSError,ValueError):
            pass
    return found


def _proc_record(pid):
    base=Path(f'/proc/{pid}')
    try:
        name=(base/'comm').read_text().strip()
        status=(base/'status').read_text().splitlines()
        rss=next((int(line.split()[1])*1024 for line in status
                  if line.startswith('VmRSS:')),0)
    except (OSError,ValueError):
        return None
    try:
        pss=next((int(line.split()[1])*1024 for line in
                  (base/'smaps_rollup').read_text().splitlines()
                  if line.startswith('Pss:')),None)
    except (OSError,ValueError):
        pss=None
    io={}
    try:
        for line in (base/'io').read_text().splitlines():
            key,value=line.split(':',1)
            if key in ('rchar','wchar','read_bytes','write_bytes','syscr','syscw'):
                io[key]=int(value.strip())
    except (OSError,ValueError):
        pass
    return name,rss,pss,io


def measure(actual_command, *, working_path, output, performance_json, interval):
    root=Path(working_path).resolve()
    report=dict(schema='icesee.issm-f0-measurement/1',
                inventory=inventory(root),command=actual_command,
                working_path=str(root),files_before=_file_totals(root),
                sampling_interval_s=interval)
    cgroup_file,job_scope=_cgroup_scope()
    report['cgroup_memory_file']=str(cgroup_file) if cgroup_file else None
    report['process_sample_scope']=str(job_scope) if job_scope else 'command_descendants'
    peak_rss=peak_pss=peak_cgroup=samples=0
    pss_available=False
    names=Counter()
    io_by_pid={}
    stop=threading.Event()
    started=time.perf_counter()
    proc=subprocess.Popen(actual_command)

    def sample():
        nonlocal peak_rss,peak_pss,peak_cgroup,samples,pss_available
        while not stop.is_set():
            rss_total=pss_total=pss_count=0
            counts=Counter()
            pids=_descendants(proc.pid) | _cgroup_processes(job_scope)
            for pid in pids:
                record=_proc_record(pid)
                if record is None: continue
                name,rss,pss,io=record
                counts[name]+=1
                rss_total+=rss
                if pss is not None:
                    pss_total+=pss
                    pss_count+=1
                last=io_by_pid.setdefault(pid,{})
                for key,value in io.items(): last[key]=max(value,last.get(key,0))
            samples+=1
            peak_rss=max(peak_rss,rss_total)
            if pss_count:
                peak_pss=max(peak_pss,pss_total)
                pss_available=True
            for name,count in counts.items(): names[name]=max(names[name],count)
            if cgroup_file:
                try: peak_cgroup=max(peak_cgroup,int(cgroup_file.read_text().strip()))
                except (OSError,ValueError): pass
            stop.wait(interval)

    thread=threading.Thread(target=sample,daemon=True)
    thread.start()
    try:
        status=proc.wait()
    finally:
        stop.set()
        thread.join(timeout=max(2.,2.*interval))
    report['measured_command']=dict(
        exit_code=status,elapsed_s=time.perf_counter()-started,samples=samples,
        process_tree_peak_rss_bytes=peak_rss,
        process_tree_peak_pss_bytes=peak_pss if pss_available else None,
        cgroup_peak_bytes=peak_cgroup if cgroup_file else None,
        process_names_peak=dict(names),
        process_io_counters={key:sum(item.get(key,0) for item in io_by_pid.values())
                             for key in ('rchar','wchar','read_bytes','write_bytes','syscr','syscw')},
        files_after=_file_totals(root),
        filesystem_metadata_operations='not measured',
    )
    if cgroup_file and cgroup_file.name=='memory.current':
        try:
            report['measured_command']['cgroup_kernel_peak_bytes']=int(
                cgroup_file.with_name('memory.peak').read_text().strip()
            )
        except (OSError,ValueError):
            pass
    if performance_json and Path(performance_json).is_file():
        report['application_performance']=json.loads(Path(performance_json).read_text())
    Path(output).parent.mkdir(parents=True,exist_ok=True)
    Path(output).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    return status


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--working-path',default='.')
    parser.add_argument('--measure',action='store_true')
    parser.add_argument('--output')
    parser.add_argument('--performance-json')
    parser.add_argument('--sample-interval',type=float,default=0.5)
    parser.add_argument('command',nargs=argparse.REMAINDER)
    args=parser.parse_args()
    if args.measure:
        actual=args.command[1:] if args.command[:1]==['--'] else args.command
        if not actual or not args.output or args.sample_interval<=0:
            parser.error('--measure requires --output, a positive interval and a command after --')
        sys.exit(measure(actual,working_path=args.working_path,output=args.output,
                         performance_json=args.performance_json,interval=args.sample_interval))
    print(json.dumps(inventory(args.working_path),indent=2))
