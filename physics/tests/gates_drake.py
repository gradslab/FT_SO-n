"""Gates G2-G4 for the Drake plant.

G2  free tumble (zero command) of a vehicle with spinning wheels: total angular momentum (world) and kinetic
    energy are conserved by Drake's integration, and the body-rate convention R^T w_W is verified against a
    pure principal-axis spin.
G3  the manuscript's benchmark (Sec. 8.2, matched protocol, J = diag(0.8,1.1,1.4)) in Drake reproduces the MATLAB
    first-entry times and peak torques (matlab/figures/direct_benchmarks.csv).
G4  a wheeled vehicle under the allocation reproduces the bus trajectory of a wheel-less body of inertia J'
    driven by the same law, i.e. the closed loop is the paper's model (46)-(49).
"""
import csv, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SIM = os.path.dirname(HERE)
sys.path[:0] = [os.path.join(SIM, 'controller'), os.path.join(SIM, 'plant')]
import son_control as C
import drake_plant as D

OUT = os.path.join(SIM, 'results', 'gates'); os.makedirs(OUT, exist_ok=True)
res = {}

# ------------------------------------------------------------------ G2
wh = D.Wheels(Js=1.5915e-5, Jt=0.85e-5, m=0.08, tau_max=1e-3, h_max=1e-2)
J = np.array([[0.061, 0.002, -0.001], [0.002, 0.058, 0.0015], [-0.001, 0.0015, 0.012]])
b = D.BodySpec('sat', 4.6, J, wheels=wh)
sysd = D.build([b], lambda t, s: [np.zeros(3)], max_step=1e-2, accuracy=1e-12)
D.set_initial(sysd, [C.expSO3(np.array([0.3, -0.2, 0.5]))], [np.array([0.05, -0.08, 0.12])],
              wheel_rates=[np.array([300.0, -200.0, 450.0])])
def HE(st):
    s = st[0]; Jp = b.J_ctrl; w = s['Omega']
    H_W = s['R'] @ (Jp @ w + s['h'])
    rel = s['wheel_rate']
    # kinetic energy: bus+rotors rigid part plus rotor spin about own axis
    E = 0.5 * w @ (Jp @ w) + 0.5 * np.sum((s['h']) ** 2) / wh.Js
    return H_W, E
H0, E0 = HE(D.current_states(sysd))
dH = dE = 0.0
for t in np.linspace(0, 100, 201)[1:]:
    sysd['sim'].AdvanceTo(t)
    H, E = HE(D.current_states(sysd))
    dH = max(dH, np.linalg.norm(H - H0) / np.linalg.norm(H0)); dE = max(dE, abs(E - E0) / E0)
# body-rate convention: pure spin about body z with no wheels: R(t) = R0 exp(w t e3^)
b2 = D.BodySpec('rb', 1.0, np.diag([1.0, 2.0, 3.0]))
s2 = D.build([b2], lambda t, s: [np.zeros(3)], accuracy=1e-12)
R0 = C.expSO3(np.array([0.4, 0.1, -0.7]))
D.set_initial(s2, [R0], [np.array([0, 0, 0.7])]); s2['sim'].AdvanceTo(3.0)
Rt = D.current_states(s2)[0]['R']
conv = np.linalg.norm(Rt - R0 @ C.expSO3(np.array([0, 0, 2.1])))
res['G2'] = dict(rel_drift_H_world=dH, rel_drift_energy=dE, body_rate_convention_err=conv,
                 passed=bool(dH < 1e-8 and dE < 1e-8 and conv < 1e-8))
print('G2', res['G2'])

# ------------------------------------------------------------------ G3
ml = {r['controller'] + '/' + r['protocol']: r for r in csv.DictReader(open(os.path.join(
    os.path.dirname(SIM), 'matlab', 'figures', 'direct_benchmarks.csv')))}
Jb = np.diag([0.8, 1.1, 1.4])
bb = np.array([1, 2, 3]) / np.sqrt(14)
g3 = {}
for name in ('FxT:1', 'FxT:0.5', 'Zou', 'Guan'):
    c = float(ml[name + '/matched']['scale'])
    pol = lambda t, st, name=name, c=c: [C.attitude_torque(st[0]['R'], st[0]['Omega'], *C.benchmark_reference(t),
                                                         Jb, name, c)[0]]
    def metric(t, st):
        Rd, wd, ud = C.benchmark_reference(t)
        tau, Re, we, ue = C.attitude_torque(st[0]['R'], st[0]['Omega'], Rd, wd, ud, Jb, name, c)
        return dict(e_R=np.linalg.norm(Re - np.eye(3)), e_W=np.linalg.norm(we), tau_norm=np.linalg.norm(tau))
    sb = D.build([D.BodySpec('rb', 1.0, Jb)], pol, max_step=5e-3, accuracy=1e-8)
    R0 = C.expSO3(2.05 * bb); Rd0, wd0, _ = C.benchmark_reference(0.0)
    D.set_initial(sb, [R0], [R0.T @ wd0])     # MATLAB: R0 = exp(2.05 b^), O0 = R0' wd0 (R_d(0) = I)
    log, status, Te = D.run(sb, 80.0, 1e-3, pol, metric, entry=(1e-3, 1e-3))
    peak = max(r['tau_norm'] for r in log)
    T_ml, pk_ml = float(ml[name + '/matched']['T_entry']), float(ml[name + '/matched']['peak_tau'])
    g3[name] = dict(c=c, drake_T_entry=Te, matlab_T_entry=T_ml, rel_T=abs(Te - T_ml) / T_ml,
                    drake_peak_tau=peak, matlab_peak_tau=pk_ml, rel_peak=abs(peak - pk_ml) / pk_ml, status=status)
    print('G3', name, g3[name])
res['G3'] = dict(cases=g3, passed=bool(all(v['rel_T'] < 2e-3 and v['rel_peak'] < 1e-2 for v in g3.values())))

# ------------------------------------------------------------------ G4
def law(Jc):
    return lambda t, st: [C.attitude_torque(st[0]['R'], st[0]['Omega'], np.eye(3), np.zeros(3), np.zeros(3),
                                            Jc, 'FxT:1', 0.2)[0]]
R0 = C.expSO3(np.radians(120) * bb)
sw = D.build([b], law(b.J_ctrl), accuracy=1e-12)
D.set_initial(sw, [R0], [np.zeros(3)], wheel_rates=[np.zeros(3)])
sn = D.build([D.BodySpec('rb', 4.6, b.J_ctrl)], law(b.J_ctrl), accuracy=1e-12)
D.set_initial(sn, [R0], [np.zeros(3)])
dev = 0.0
t = 0.0
while True:     # compare until first entry into the 1e-4 ball (the law is non-Lipschitz at the equilibrium)
    t += 0.1
    sw['sim'].AdvanceTo(t); sn['sim'].AdvanceTo(t)
    a, c_ = D.current_states(sw)[0], D.current_states(sn)[0]
    dev = max(dev, np.linalg.norm(a['R'] - c_['R']) + np.linalg.norm(a['Omega'] - c_['Omega']))
    if max(np.linalg.norm(c_['R'] - np.eye(3)), np.linalg.norm(c_['Omega']) / 0.2) < 1e-4 or t > 200:
        break
res['G4'] = dict(max_bus_state_deviation=dev, compared_until_s=t, passed=bool(dev < 1e-6))
print('G4', res['G4'])
json.dump(res, open(os.path.join(OUT, 'g2_g4_drake.json'), 'w'), indent=1, default=float)
print('ALL PASSED' if all(v['passed'] for v in res.values()) else 'SOME GATE FAILED')
