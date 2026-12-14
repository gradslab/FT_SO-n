"""Gate G1: the Python controller port equals the manuscript's MATLAB code at random states.

Writes random states, evaluates the MATLAB functions in matlab/ with MATLAB R2024b (-batch), and compares.
Usage: .venv/bin/python tests/check_port_vs_matlab.py
"""
import json, os, subprocess, sys
import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(SIM, 'controller'))
import son_control as C

MATLAB = os.environ.get('MATLAB', '/Applications/MATLAB_R2024b.app/bin/matlab')
REF = os.path.join(os.path.dirname(SIM), 'matlab')
OUT = os.path.join(SIM, 'results', 'gates')
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(7)
N = 40


def rand_rot(n, max_angle):
    B = C.skew_basis(n)
    v = rng.normal(size=B.shape[0])
    return expm(C.hat_basis(max_angle * rng.uniform(0.05, 1) * v / np.linalg.norm(v), B))


rows = []   # each row: kind, args..., python output
for n in (3, 4):
    B = C.skew_basis(n)
    for beta in (0.0, 0.04):
        for mode in ('linear', 'FT', 'FxT'):
            for _ in range(N // 4):
                R = rand_rot(n, 3.0)
                w = rng.normal(size=B.shape[0]) * rng.uniform(0.01, 2)
                rows.append(dict(kind='poly', n=n, beta=beta, mode=mode, R=R.tolist(), w=w.tolist(),
                                 py=C.polynomial_chart_feedback(R, w, B, beta, mode).tolist()))
J = np.diag([0.8, 1.1, 1.4])
for name in ('FxT:1', 'FxT:0.5', 'Zou', 'Guan'):
    for _ in range(N // 2):
        R = rand_rot(3, 2.8); Rd = rand_rot(3, 1.0)
        Om, wd, ud = rng.normal(size=3), rng.normal(size=3) * .5, rng.normal(size=3) * .3
        c = rng.uniform(0.05, 4)
        tau = C.attitude_torque(R, Om, Rd, wd, ud, J, name, c)[0]
        rows.append(dict(kind='torque', name=name, R=R.tolist(), Rd=Rd.tolist(), Om=Om.tolist(), wd=wd.tolist(),
                         ud=ud.tolist(), c=c, py=tau.tolist()))
for g in (0.5, 1.0, 2.0):
    for mode in ('FT', 'FxT'):
        for _ in range(N // 4):
            th, om = rng.uniform(-3.0, 3.0), rng.normal()
            R = C.expSO3(np.array([th, 0, 0]))
            u = C.radial_chart_feedback(R, np.array([om, 0, 0]), g, mode)
            rows.append(dict(kind='axis', g=g, mode=mode, th=th, om=om, py=float(u[0]), py_off=float(np.abs(u[1:]).max())))

inp = os.path.join(OUT, 'g1_states.json')
json.dump(rows, open(inp, 'w'))
script = f"""
addpath('{REF}'); s=jsondecode(fileread('{inp}')); out=cell(numel(s),1);
J=diag([.8 1.1 1.4]);
for k=1:numel(s)
  e=s(k); if iscell(s), e=s{{k}}; end
  switch e.kind
    case 'poly'
      B=skew_basis(e.n); out{{k}}=polynomial_chart_feedback(e.R,e.w,B,e.beta,e.mode);
    case 'torque'
      out{{k}}=attitude_torque(e.R,e.Om,e.Rd,e.wd,e.ud,J,e.name,e.c);
    case 'axis'
      out{{k}}=fixed_axis_feedback(e.th,e.om,e.g,e.mode,'radial');
  end
end
fid=fopen('{OUT}/g1_matlab.json','w'); fprintf(fid,'%s',jsonencode(out)); fclose(fid);
"""
mfile = os.path.join(OUT, 'g1_eval.m'); open(mfile, 'w').write(script)
r = subprocess.run([MATLAB, '-batch', f"run('{mfile}')"], capture_output=True, text=True)
if r.returncode:
    print(r.stdout[-3000:], r.stderr[-3000:]); sys.exit(1)
ml = json.load(open(os.path.join(OUT, 'g1_matlab.json')))
worst = {}
for row, m in zip(rows, ml):
    py = np.atleast_1d(np.array(row['py'], float)); m = np.atleast_1d(np.array(m, float))
    err = np.abs(py - m).max() / max(1.0, np.abs(m).max())
    key = row['kind'] + ':' + str(row.get('n', '')) + ':' + str(row.get('mode', row.get('name', '')))
    worst[key] = max(worst.get(key, 0.0), err)
    if row['kind'] == 'axis':
        worst['axis_offaxis'] = max(worst.get('axis_offaxis', 0.0), row['py_off'])
ok = all(v < 1e-9 for v in worst.values())
summary = dict(n_states=len(rows), worst_relative_error=worst, passed=ok)
json.dump(summary, open(os.path.join(OUT, 'g1_port_vs_matlab.json'), 'w'), indent=1)
print(json.dumps(summary, indent=1))
sys.exit(0 if ok else 2)
