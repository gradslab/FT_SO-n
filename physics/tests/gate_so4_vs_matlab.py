"""Gate G5: the two-Astrobee Drake run of E4 is the manuscript's SO(4) closed loop.

Compares, along the whole trajectory, ||I - R||_F, ||Omega|| and ||u|| of the Drake pair (time-dilated by s) with
the MATLAB reduced SO(4) traces (matlab/figures/physical_06.csv for beta = 0, physical_07.csv for beta = 0.04):
MATLAB time tau = s t, rate x s, input x s^2. Also compares first-entry times at 1e-4.
"""
import csv, json, os, pickle
import numpy as np
SIM = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
d = pickle.load(open(os.path.join(SIM, 'results', 'experiments', 'E4_astrobee_pair_so4.pkl'), 'rb'))
s = d['s']
out = {}
for key, f, Tml in (('beta=0.0', 'physical_06.csv', 4.3305), ('beta=0.04', 'physical_07.csv', 4.2697)):
    rows = list(csv.DictReader(open(os.path.join(os.path.dirname(SIM), 'matlab', 'figures', f))))
    tm = np.array([float(r['t']) for r in rows])
    eR = np.array([float(r['attitude_error']) for r in rows])
    eW = np.array([float(r['rate_error']) for r in rows])
    uu = np.array([float(r['input_norm']) for r in rows])
    log = d['runs'][key]['log']
    t = np.array([r['t'] for r in log]) * s
    keep = t <= tm[-1]
    dr = np.abs(np.interp(t[keep], tm, eR) - np.array([r['e_R'] for r in log])[keep]).max()
    dw = np.abs(np.interp(t[keep], tm, eW) - np.array([r['e_W'] for r in log])[keep] / s).max()
    du = np.abs(np.interp(t[keep], tm, uu) - np.array([r['u_norm'] for r in log])[keep] / s ** 2).max()
    T = d['runs'][key]['T_entry'] * s
    out[key] = dict(max_abs_diff_attitude=dr, max_abs_diff_rate=dw, max_abs_diff_input=du,
                    max_attitude=eR.max(), max_rate=eW.max(), max_input=uu.max(),
                    T_entry_drake_undilated=T, T_entry_matlab=Tml, rel_T=abs(T - Tml) / Tml)
    out[key]['passed'] = bool(dr < 1e-3 * eR.max() and dw < 1e-3 * eW.max() and du < 1e-2 * uu.max()
                              and out[key]['rel_T'] < 1e-3)
json.dump(out, open(os.path.join(SIM, 'results', 'gates', 'g5_so4_pair_vs_matlab.json'), 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
