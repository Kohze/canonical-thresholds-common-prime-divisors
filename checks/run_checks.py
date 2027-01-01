"""Reproduce the included JSON tables, optionally checking Lean files as well.

Python 3.11+. Full run: python checks/run_checks.py --lean
Reduced run: python checks/run_checks.py --lean --quick
The reduced option compares smaller tables against the matching parts
of the stored reports. No publication files are written.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import json
import os
import subprocess
import sys
import tempfile
import time

src = Path(__file__).resolve().parent


def run_test(path, quick):
    start = time.perf_counter()
    lean = path.suffix=='.lean'
    cmd = (['lean','+leanprover/lean4:v4.37.1',path.name] if lean
           else [sys.executable,'-B',path.name])
    if quick and not lean:
        if path.stem in ('split_points','gaussian_norm','critical_cube'):
            cmd += ['--max-power','8']
        if path.stem in ('critical_constant','binary_cutoff'):
            cmd += ['--quick']
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp)/path.name).write_bytes(path.read_bytes())
        env = os.environ.copy()
        env.pop('PYTHONOPTIMIZE',None)
        r = subprocess.run(cmd,cwd=tmp,capture_output=True,env=env)
    if r.returncode:
        raise RuntimeError(path.name+' failed\n'+(r.stdout+r.stderr).decode('utf-8','replace')[-2400:])
    text = r.stdout.decode('utf-8')
    if lean:
        if 'sorryAx' in text or 'declaration uses' in text or 'depends on axioms' not in text:
            raise ValueError(path.name+' check dependencies\n'+text)
        verdict = 'accepted (printed dependencies checked for sorryAx)'
    else:
        expected = json.loads(path.with_suffix('.json').read_text(encoding='utf-8'))
        actual = json.loads(text)
        if quick:
            for field in ('runs','results'):
                if field in actual and isinstance(actual[field],list):
                    assert len(actual[field])>0
                    expected[field] = expected[field][:len(actual[field])]
        if actual!=expected:
            raise ValueError(path.name+' output did not match '+path.with_suffix('.json').name)
        verdict = 'passed (quick report matched)' if quick else 'passed (report matched)'
    return f'{path.name} {verdict} in {time.perf_counter()-start:.1f} s'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    parser = argparse.ArgumentParser()
    parser.add_argument('--lean',action='store_true')
    parser.add_argument('--quick',action='store_true')
    parser.add_argument('--jobs',type=int,default=3)
    args = parser.parse_args()
    tests = [p for p in src.glob('*.py') if p.name!='run_checks.py']
    if args.lean:
        tests += list(src.glob('*.lean'))
    assert tests
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for fut in as_completed([pool.submit(run_test,p,args.quick) for p in sorted(tests)]):
            print(fut.result(),flush=True)

