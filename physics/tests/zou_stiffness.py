"""Why the four-law benchmark runs on Astrobee: integration cost of the law of Zou et al. for three inertias.

Integrates the reduced rigid-body model (R_dot = R hat(w), J w_dot = tau - w x J w) under Zou et al.'s torque law with
RK45 (rtol 1e-7, atol 1e-9) over the first 0.05 s of the benchmark, and prints the number of accepted steps.
Usage: python3 tests/zou_stiffness.py
"""
import os, sys, time
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__)); SIM = os.path.dirname(HERE)
sys.path[:0] = [os.path.join(SIM, d) for d in ('controller', 'experiments', 'plant')]
import son_control as C
import platforms as PF

B_AXIS = np.array([1, 2, 3]) / np.sqrt(14)
R0 = C.expSO3(2.05 * B_AXIS)


def rhs(J):
    def f(t, y):
        R = y[:9].reshape(3, 3); w = y[9:]
        Rd, wd, ud = C.benchmark_reference(t, 1.0)
        tau = C.attitude_torque(R, w, Rd, wd, ud, J, 'Zou', 1.0)[0]
        wh = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
        return np.r_[(R @ wh).ravel(), np.linalg.solve(J, tau - np.cross(w, J @ w))]
    return f


if __name__ == '__main__':
    for name, J in [('paper inertia diag(0.8, 1.1, 1.4)', np.diag([0.8, 1.1, 1.4])),
                    ('Astrobee', PF.astrobee('bumble').J_ctrl), ('3U CubeSat', PF.cubesat('sat').J_ctrl)]:
        y0 = np.r_[R0.ravel(), R0.T @ C.benchmark_reference(0.0, 1.0)[1]]
        t0 = time.time()
        sol = solve_ivp(rhs(J), (0, 0.05), y0, method='RK45', rtol=1e-7, atol=1e-9)
        print(f'{name:36s} accepted steps over 0.05 s: {sol.t.size - 1:6d}   ({time.time() - t0:.1f} s wall)')
