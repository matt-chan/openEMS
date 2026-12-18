# -*- coding: utf-8 -*-
"""
Palace solver settings against memory: the flex on a fixed mesh, one variant at a time, each against the
first (the reference) for the resonance, |S11| and |S21| over the band, with its peak memory (the summed
resident size of the ranks, sampled every second), wall time and whether every linear solve converged.

    python3 palace_mem.py <base config.json> <out folder> <variant> [<variant> ...]

A variant is name:key=value,key=value with keys
    np         MPI ranks (6)
    bin        Palace launcher (installs/palace-xsmm/bin/palace)
    mesh       the mesh file
    order      Solver.Order
    any other  a Solver.Linear field, value as JSON (Tol=1e-7, PCMatReal=true, MaxSize=30)
Results go to <out folder>/<name>/ and one line each to <out folder>/summary.txt.
"""
import os, sys, json, csv, time, subprocess, signal, re

HERE = os.path.dirname(os.path.abspath(__file__))
INST = os.path.expanduser('~/personal/openEMS/installs')
sys.path.insert(0, HERE)
from palace_res import res


def rss_mb():
    """ summed resident size of the Palace ranks, MB """
    out = subprocess.run(['ps', '-axo', 'rss=,comm='], capture_output=True, text=True).stdout
    return sum(int(l.split()[0]) for l in out.splitlines() if 'palace-arm64.bin' in l) / 1024


def free_mb():
    out = subprocess.run(['vm_stat'], capture_output=True, text=True).stdout
    return sum(int(l.split()[-1].rstrip('.')) for l in out.splitlines()
               if re.match(r'Pages (free|inactive|speculative)', l)) * 16384 / 2 ** 20


def sparams(d):
    rows = list(csv.reader(open(os.path.join(d, 'port-S.csv'))))[1:]
    return {round(float(r[0]), 6): (float(r[1]), float(r[3]) if len(r) > 3 else None) for r in rows}


def run(base, outdir, spec):
    name, _, kv = spec.partition(':')
    opts = dict(np='6', bin=f'{INST}/palace-xsmm/bin/palace')
    for item in filter(None, kv.split(',')):
        k, v = item.split('=', 1)
        opts[k] = v
    c = json.load(open(base))
    c['Model'].pop('Refinement', None)
    if 'mesh' in opts:
        c['Model']['Mesh'] = opts.pop('mesh')
    if 'order' in opts:
        c['Solver']['Order'] = int(opts.pop('order'))
    np_, binp = opts.pop('np'), opts.pop('bin')
    for k, v in opts.items():
        c['Solver']['Linear'][k] = json.loads(v)
    d = os.path.join(outdir, name)
    os.makedirs(d, exist_ok=True)
    c['Problem']['Output'] = os.path.join(d, 'postpro')
    cfg = os.path.join(d, 'flex.json')
    json.dump(c, open(cfg, 'w'), indent=1)
    env = dict(os.environ, PATH='/opt/homebrew/bin:' + os.environ['PATH'])
    t0, peak, killed = time.time(), 0.0, False
    with open(os.path.join(d, 'run.log'), 'w') as log:
        p = subprocess.Popen([binp, '-np', np_, cfg], stdout=log, stderr=subprocess.STDOUT, cwd=d, env=env,
                             start_new_session=True)
        while p.poll() is None:
            peak = max(peak, rss_mb())
            if free_mb() < 2500:
                os.killpg(p.pid, signal.SIGTERM)
                killed = True
            time.sleep(1)
    wall = time.time() - t0
    text = open(os.path.join(d, 'run.log')).read()
    conv = len(re.findall(r'solver converged in', text))
    fail = len(re.findall(r'did not converge|not converged', text))
    its = [int(v) for v in re.findall(r'GMRES solver converged in (\d+) iterations', text)]
    m = re.search(r'Total\s+([0-9.]+[KMG])\s', text.split('Peak Memory')[-1]) if 'Peak Memory' in text else None
    unk = re.search(r'ND \(p = \d\): (\d+)', text)
    r = dict(name=name, killed=killed, wall_s=round(wall, 1), peak_rss_gb=round(peak / 1024, 2),
             palace_hwm=m.group(1) if m else None, nd=int(unk.group(1)) if unk else None,
             solves=conv, unconverged=fail, its_max=max(its) if its else None)
    try:
        fr, _ = res(os.path.join(d, 'postpro'))
        r['f_res'] = fr
    except Exception as e:
        r['error'] = str(e)
    return r, d


if __name__ == '__main__':
    base, outdir, specs = sys.argv[1], sys.argv[2], sys.argv[3:]
    os.makedirs(outdir, exist_ok=True)
    ref = None
    for spec in specs:
        r, d = run(base, outdir, spec)
        if 'f_res' in r:
            s = sparams(os.path.join(d, 'postpro'))
            if ref is None:
                ref = (r, s)
            else:
                rs = ref[1]
                common = sorted(set(s) & set(rs))
                r['d_s11_db'] = max(abs(s[f][0] - rs[f][0]) for f in common)
                if s[common[0]][1] is not None:
                    r['d_s21_db'] = max(abs(s[f][1] - rs[f][1]) for f in common)
                r['d_fres_mhz'] = [round(a - b, 4) for a, b in zip(r['f_res'], ref[0]['f_res'])]
        line = json.dumps(r)
        print(line, flush=True)
        with open(os.path.join(outdir, 'summary.txt'), 'a') as f:
            f.write(line + '\n')
