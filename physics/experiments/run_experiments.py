"""Physics-engine experiments (Drake) for the manuscript's numerical studies on real platforms.

The control laws are the manuscript's, unchanged (controller/son_control.py, verified against the MATLAB code).
Each experiment is the manuscript's experiment run in dilated time t -> t/s (Prop. 20): the reduced feedback is
u_s(R, W) = s^2 u(R, W / s), the reference (if any) is R_d(s t), and initial rates are multiplied by s, so the
physical trajectory is exactly R_s(t) = R_1(s t). The single constant s is the largest value for which the
unscaled run's actuator demand, rescaled exactly (torque ~ s^2, rate and momentum ~ s), stays within 80 % of the
platform's limits, so no saturation is ever active and the nominal model of the paper holds.

  E1 cubesat_chart_ft    Prop. 16 / Fig. 2(a): FT law (42), radial charts gamma = 1 and 0.5, rest-to-rest 165 deg
  E2 cubesat_benchmark   Sec. 8.2 / Fig. 5, Table 1: FxT gamma = 1, 0.5, Zou et al., Guan et al., matched protocol
  E3 astrobee_tracking   Sec. 8.2 reference: FxT gamma = 1 (Cayley chart) tracking on one Astrobee in the ISS
  E4 astrobee_pair_so4   Sec. 8.2 / Fig. 4: FxT on SO(4), polynomial charts beta = 0 and 0.04, Bumble + Honey

Usage: .venv/bin/python experiments/run_experiments.py [E1 E2 E3 E4]
"""
import json, os, pickle, sys, time
import numpy as np
from scipy.linalg import expm
HERE = os.path.dirname(os.path.abspath(__file__)); SIM = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(SIM, 'controller'), os.path.join(SIM, 'plant')]
import son_control as C
import so4_pair as P4
import drake_plant as D
import platforms as PF

OUT = os.path.join(SIM, 'results', 'experiments'); os.makedirs(OUT, exist_ok=True)
I3 = np.eye(3)
B_AXIS = np.array([1, 2, 3]) / np.sqrt(14)          # initial-error axis of the manuscript's SO(3) studies
MARGIN = 0.8
ACC = 1e-8                                          # Drake RK5 target accuracy (MATLAB used rtol 1e-7, atol 1e-9)
# Zou et al.'s law multiplies its non-Lipschitz terms by J^-1; on the CubeSat inertia it slides along z = 0 and needs
# ~1e6 steps per simulated second at 1e-8. It is run at 1e-6, and E2 records a 1e-6 vs 1e-8 sensitivity check.
ACC_LAW = {'Zou': 1e-6}


def summarize(log, keys):
    return {k: float(np.nanmax([r[k] for r in log])) for k in keys}


def save(name, payload):
    pickle.dump(payload, open(os.path.join(OUT, name + '.pkl'), 'wb'))
    meta = {k: v for k, v in payload.items() if k != 'runs'}
    meta['runs'] = {k: {kk: vv for kk, vv in r.items() if kk != 'log'} for k, r in payload['runs'].items()}
    json.dump(meta, open(os.path.join(OUT, name + '.json'), 'w'), indent=1,
              default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o))


# ------------------------------------------------------------------ single SO(3) vehicle helpers
def so3_policy(law, J, c, s, ref):
    """law: controller name for attitude_torque; ref(t, s) -> (Rd, wd, ud); total reduced scale c*s."""
    def pol(t, st):
        Rd, wd, ud = ref(t, s)
        return [C.attitude_torque(st[0]['R'], st[0]['Omega'], Rd, wd, ud, J, law, c * s)[0]]
    return pol


def so3_metric(law, J, c, s, ref, body):
    def met(t, st):
        Rd, wd, ud = ref(t, s)
        tau, Re, we, ue = C.attitude_torque(st[0]['R'], st[0]['Omega'], Rd, wd, ud, J, law, c * s)
        m = dict(e_R=np.linalg.norm(Re - I3), e_W=np.linalg.norm(we), att_deg=C.attitude_error_deg(Re),
                 rate=np.linalg.norm(st[0]['Omega']), tau_norm=np.linalg.norm(tau))
        Om = st[0]['Omega']
        if body.wheels is not None:
            tm = -(tau + np.cross(Om, st[0]['h']))
            m.update(wheel_tau=np.abs(tm).max(), wheel_h=np.abs(st[0]['h']).max(),
                     wheel_rpm=np.abs(st[0]['wheel_rate']).max() * 60 / (2 * np.pi))
        else:
            alpha = np.linalg.solve(body.J_ctrl, tau - np.cross(Om, body.J_ctrl @ Om))
            m.update(alpha=np.linalg.norm(alpha))
        return m
    return met


def run_so3(body, law, c, s, ref, R0, W0_fn, eps, t_final, dt, acc=None):
    J = body.J_ctrl
    pol = so3_policy(law, J, c, s, ref)
    acc = ACC_LAW.get(law, ACC) if acc is None else acc
    sysd = D.build([body], pol, max_step=min(1e-2, 1e-2 / s), accuracy=acc)
    W0 = W0_fn(s)
    D.set_initial(sysd, [R0], [W0], wheel_rates=[np.zeros(3)] if body.wheels is not None else None)
    t0 = time.time()
    log, status, Te = D.run(sysd, t_final / s, dt / s, pol, so3_metric(law, J, c, s, ref, body),
                            entry=(eps, eps * s))
    return dict(log=log, status=status, T_entry=Te, s=s, c=c, law=law, wall_s=time.time() - t0, accuracy=acc)


def scale_for(peaks, body):
    """largest s with actuator demand inside MARGIN x limits (exact scaling of an s = 1 run)."""
    if body.wheels is not None:
        w = body.wheels
        return min(np.sqrt(MARGIN * w.tau_max / peaks['wheel_tau']), MARGIN * w.h_max / peaks['wheel_h'])
    return min(MARGIN * PF.ASTROBEE_OMEGA_MAX / peaks['rate'], np.sqrt(MARGIN * PF.ASTROBEE_ALPHA_MAX / peaks['alpha']))


REG = lambda t, s: (I3, np.zeros(3), np.zeros(3))
TRACK = lambda t, s: C.benchmark_reference(t, s)


# ------------------------------------------------------------------ E1
def E1():
    theta0 = np.radians(165.0)
    R0 = C.expSO3(theta0 * B_AXIS)
    eps = 1e-6                                              # Fig. 2(a) uses 1e-6
    runs, peaks = {}, {}
    for g in (1.0, 0.5):
        r = run_so3(PF.cubesat('sat'), f'FT:{g}', 1.0, 1.0, REG, R0, lambda s: np.zeros(3), eps, 60, 1e-3)
        peaks[g] = summarize(r['log'], ['wheel_tau', 'wheel_h'])
        print('E1 unscaled', g, r['status'], r['T_entry'], peaks[g], f"{r['wall_s']:.1f}s")
    s = min(scale_for(peaks[g], PF.cubesat('sat')) for g in peaks)
    for g in (1.0, 0.5):
        r = run_so3(PF.cubesat('sat'), f'FT:{g}', 1.0, s, REG, R0, lambda s: np.zeros(3), eps, 60, 1e-3)
        r['peaks'] = summarize(r['log'], ['wheel_tau', 'wheel_h', 'wheel_rpm', 'tau_norm', 'rate'])
        r['peaks_unscaled'] = peaks[g]
        runs[f'gamma={g}'] = r
        print('E1 scaled', g, r['status'], r['T_entry'], r['peaks'], f"{r['wall_s']:.1f}s")
    x0 = 2 * np.tan(theta0 / 2)
    p = C.P_MINUS
    pred = (1 + x0 ** 2) ** ((0.5 - 1) * (1 - p) / (2 * (2 - p)))
    meas = runs['gamma=0.5']['T_entry'] / runs['gamma=1.0']['T_entry']
    save('E1_cubesat_chart_ft', dict(experiment='E1', s=s, theta0_deg=165.0, axis=B_AXIS, eps=eps,
                                     ratio_predicted_eq33=pred, ratio_measured=meas, runs=runs))
    print('E1 ratio predicted (33)', pred, 'measured', meas)


# ------------------------------------------------------------------ E2
def E2():
    # Table 1 / Fig. 5 benchmark on Astrobee. On the CubeSat inertia Zou's law needs ~1e6 integration steps per
    # simulated second (its non-Lipschitz terms are scaled by J^-1), so the four-law comparison uses Astrobee.
    R0 = C.expSO3(2.05 * B_AXIS)
    W0 = lambda s: R0.T @ C.benchmark_reference(0.0, s)[1]
    eps = 1e-3
    body = PF.astrobee('bumble')
    laws = ['FxT:1', 'FxT:0.5', 'Zou', 'Guan']
    cm, peaks, info = {}, {}, {}
    for law in laws:            # the manuscript's matched protocol, on the Astrobee inertia
        r1 = run_so3(body, law, 1.0, 1.0, TRACK, R0, W0, eps, 80, 1e-3)
        cm[law] = r1['T_entry'] / 5.0
        rm = run_so3(body, law, cm[law], 1.0, TRACK, R0, W0, eps, 80, 1e-3)
        peaks[law] = summarize(rm['log'], ['rate', 'alpha'])
        info[law] = dict(T_unscaled=r1['T_entry'], c_matched=cm[law], T_matched=rm['T_entry'],
                         peaks_matched=peaks[law], accuracy=rm['accuracy'])
        print('E2', law, info[law], f"{r1['wall_s'] + rm['wall_s']:.1f}s", flush=True)
    s = min(scale_for(peaks[l], body) for l in laws)
    runs = {}
    for law in laws:
        r = run_so3(body, law, cm[law], s, TRACK, R0, W0, eps, 80, 1e-3)
        r['peaks'] = summarize(r['log'], ['rate', 'alpha', 'tau_norm'])
        r.update(info[law]); runs[law] = r
        print('E2 scaled', law, r['status'], r['T_entry'], r['peaks'], f"{r['wall_s']:.1f}s", flush=True)
    save('E2_astrobee_benchmark', dict(experiment='E2', s=s, eps=eps, runs=runs))
    # tolerance check: Zou's matched run at the 1e-8 accuracy used for the other laws
    rz = run_so3(body, 'Zou', cm['Zou'], 1.0, TRACK, R0, W0, eps, 80, 1e-3, acc=1e-8)
    runs['Zou']['tolerance_check'] = dict(T_matched_acc1e6=info['Zou']['T_matched'], T_matched_acc1e8=rz['T_entry'],
                                          peaks_acc1e8=summarize(rz['log'], ['rate', 'alpha']), wall_s_acc1e8=rz['wall_s'])
    print('E2 Zou tolerance check', runs['Zou']['tolerance_check'], flush=True)
    save('E2_astrobee_benchmark', dict(experiment='E2', s=s, eps=eps, runs=runs))


# ------------------------------------------------------------------ E3
def E3():
    R0 = C.expSO3(2.05 * B_AXIS)
    W0 = lambda s: R0.T @ C.benchmark_reference(0.0, s)[1]
    eps = 1e-4
    body = PF.astrobee('bumble')
    r1 = run_so3(body, 'FxT:1', 1.0, 1.0, TRACK, R0, W0, eps, 80, 1e-3)
    pk = summarize(r1['log'], ['rate', 'alpha'])
    s = scale_for(pk, body)
    r = run_so3(body, 'FxT:1', 1.0, s, TRACK, R0, W0, eps, 80, 1e-3)
    r['peaks'] = summarize(r['log'], ['rate', 'alpha', 'tau_norm']); r['peaks_unscaled'] = pk
    r['T_unscaled'] = r1['T_entry']
    print('E3', r1['T_entry'], pk, '-> s', s, r['status'], r['T_entry'], r['peaks'])
    save('E3_astrobee_tracking', dict(experiment='E3', s=s, eps=eps, runs={'FxT:1': r}))


# ------------------------------------------------------------------ E4
def run_pair(beta, s, eps, t_final, dt):
    m = 6
    v = np.arange(1, m + 1.0)
    Re0 = expm(C.hat_basis(2.35 * v / np.linalg.norm(v), P4.B4))       # manuscript SO(4) initial state
    We0 = np.linspace(0.6, -0.4, m)
    p0, q0 = P4.split(Re0)
    w = P4.Minv @ (s * We0)
    w1, w2 = w[:3], w[3:]
    bodies = [PF.astrobee('bumble', PF.ISS_JPM_CENTER + [0, 0.40, 0]),
              PF.astrobee('honey', PF.ISS_JPM_CENTER + [0, -0.40, 0])]
    J1, J2 = bodies[0].J_ctrl, bodies[1].J_ctrl

    def reduced(st):
        p, q = st[0]['quat'], st[1]['quat']
        R = P4.R4(p / np.linalg.norm(p), q / np.linalg.norm(q))
        W = P4.M @ np.r_[st[0]['Omega'], st[1]['Omega']]
        u = s ** 2 * C.polynomial_chart_feedback(R, W / s, P4.B4, beta, 'FxT')
        return R, W, u

    def pol(t, st):
        R, W, u = reduced(st)
        a = P4.Minv @ u
        out = []
        for k, Jk in enumerate((J1, J2)):
            Om = st[k]['Omega']
            out.append(np.cross(Om, Jk @ Om) + Jk @ a[3 * k:3 * k + 3])
        return out

    def met(t, st):
        R, W, u = reduced(st)
        a = P4.Minv @ u
        th = P4.plane_angles(R)
        mm = dict(e_R=np.linalg.norm(R - np.eye(4)), e_W=np.linalg.norm(W), u_norm=np.linalg.norm(u),
                  plane1_deg=np.degrees(th[0]), plane2_deg=np.degrees(th[1]),
                  sigma_IplusR=np.linalg.svd(np.eye(4) + R, compute_uv=False).min())
        for k, nm in enumerate(('bumble', 'honey')):
            mm[nm + '_att_deg'] = np.degrees(2 * np.arccos(min(1.0, abs(st[k]['quat'][0]) / np.linalg.norm(st[k]['quat']))))
            mm[nm + '_rate'] = np.linalg.norm(st[k]['Omega'])
            mm[nm + '_alpha'] = np.linalg.norm(a[3 * k:3 * k + 3])
        mm['rate'] = max(mm['bumble_rate'], mm['honey_rate']); mm['alpha'] = max(mm['bumble_alpha'], mm['honey_alpha'])
        return mm

    sysd = D.build(bodies, pol, max_step=min(1e-2, 1e-2 / s), accuracy=ACC)
    D.set_initial(sysd, [P4.quat_to_R3(p0), P4.quat_to_R3(q0)], [w1, w2], quats=[p0, q0])
    t0 = time.time()
    log, status, Te = D.run(sysd, t_final / s, dt / s, pol, met, entry=(eps, eps * s))
    return dict(log=log, status=status, T_entry=Te, s=s, beta=beta, p0=p0, q0=q0, wall_s=time.time() - t0,
                initial_att_deg=(log[0]['bumble_att_deg'], log[0]['honey_att_deg']))


def E4():
    eps = 1e-4
    pk = {}
    for beta in (0.0, 0.04):
        r1 = run_pair(beta, 1.0, eps, 12, 1e-3)
        pk[beta] = summarize(r1['log'], ['rate', 'alpha'])
        print('E4 unscaled', beta, r1['status'], r1['T_entry'], pk[beta], r1['initial_att_deg'], f"{r1['wall_s']:.1f}s")
    s = min(scale_for(pk[b], PF.astrobee('x')) for b in pk)
    runs = {}
    for beta in (0.0, 0.04):
        r = run_pair(beta, s, eps, 12, 1e-3)
        r['peaks'] = summarize(r['log'], ['rate', 'alpha', 'u_norm']); r['peaks_unscaled'] = pk[beta]
        runs[f'beta={beta}'] = r
        print('E4 scaled', beta, r['status'], r['T_entry'], r['peaks'])
    save('E4_astrobee_pair_so4', dict(experiment='E4', s=s, eps=eps, runs=runs))


if __name__ == '__main__':
    todo = sys.argv[1:] or ['E1', 'E2', 'E3', 'E4']
    for e in todo:
        globals()[e]()
