"""Line-by-line Python port of the manuscript's MATLAB controllers (../matlab).

Nothing here is a new controller. Each function mirrors one MATLAB file:
  skew_basis / hat_basis / vee_basis  <- skew_basis.m, hat_basis.m, vee_basis.m
  auxiliary_law                       <- auxiliary_law.m   (laws (42) FT and (43) FxT, paper gains)
  polynomial_chart_feedback           <- polynomial_chart_feedback.m  (chart f_beta o alpha_C, Example 14)
  attitude_torque                     <- attitude_torque.m (radial chart (30) FxT, Zou et al., Guan et al.)
  radial_chart_feedback               <- the reducedFeedback branch of attitude_torque.m with the auxiliary
                                         law selectable ('FT' or 'FxT'), used for the Prop. 16 comparison.
The port is checked against MATLAB R2024b at random states by tests/check_port_vs_matlab.py.
The only addition is the time-scaling constant c of Prop. 20, u_c(R, w) = c^2 u(R, w / c), which the
manuscript already applies in its benchmark (attitude_torque.m takes c).
"""
import numpy as np

P_MINUS, P_PLUS = 0.65, 1.35          # exponents p-, p+ of Sec. 8.2
GAINS_FT = (2.0, 2.5)                 # (k1, k2) of law (42)
GAINS_FXT_PLUS = (0.8, 0.8)           # (k1+, k2+) of law (43)


def sp(x, p):
    """signed power <x>^p, componentwise"""
    return np.sign(x) * np.abs(x) ** p


def skew_basis(n):
    m = n * (n - 1) // 2
    B = np.zeros((m, n, n))
    if n == 3:
        B[0] = [[0, 0, 0], [0, 0, -1], [0, 1, 0]]
        B[1] = [[0, 0, 1], [0, 0, 0], [-1, 0, 0]]
        B[2] = [[0, -1, 0], [1, 0, 0], [0, 0, 0]]
    else:
        k = 0
        for i in range(n):
            for j in range(i + 1, n):
                B[k, j, i] = 1.0
                B[k, i, j] = -1.0
                k += 1
    return B


def hat_basis(x, B):
    return np.tensordot(x, B, axes=1)


def vee_basis(A, B):
    return 0.5 * np.einsum('kij,ij->k', B, A)


def auxiliary_law(x, y, mode):
    if mode == 'linear':
        return -2 * x - 2.5 * y
    if mode in ('FT', 'FxT'):
        v = -2 * sp(x, P_MINUS / (2 - P_MINUS)) - 2.5 * sp(y, P_MINUS)
        if mode == 'FxT':
            v = v - 0.8 * sp(x, P_PLUS / (2 - P_PLUS)) - 0.8 * sp(y, P_PLUS)
        return v
    raise ValueError(mode)


def polynomial_chart_feedback(R, w, B, beta, mode):
    """Reduced input u for chart alpha_beta = f_beta o alpha_C at the current (R, w). Returns NaN off-domain."""
    n = R.shape[0]
    I = np.eye(n)
    m = w.size
    if 1.0 / np.linalg.cond(R + I, 1) < 1e-13:
        return np.full(m, np.nan)
    x = vee_basis(2 * (R - I) @ np.linalg.inv(R + I), B)
    A = hat_basis(x, B)
    L = I + A / 2
    M = I - A / 2
    W = hat_basis(w, B)
    Q = L @ W @ M
    y = vee_basis(Q, B)
    bC = vee_basis((Q @ W @ M - L @ W @ Q) / 2, B)
    D = (1 + beta * (x @ x)) * np.eye(m) + 2 * beta * np.outer(x, x)
    xi = (1 + beta * (x @ x)) * x
    eta = D @ y
    b = D @ bC + beta * (4 * (x @ y) * y + 2 * (y @ y) * x)
    v = auxiliary_law(xi, eta, mode)
    return vee_basis(np.linalg.solve(L, hat_basis(np.linalg.solve(D, v - b), B)) @ np.linalg.inv(M), B)


# ---------------------------------------------------------------- SO(3) utilities as in attitude_torque.m
def hat(x):
    return np.array([[0, -x[2], x[1]], [x[2], 0, -x[0]], [-x[1], x[0], 0]])


def vee(A):
    return np.array([A[2, 1] - A[1, 2], A[0, 2] - A[2, 0], A[1, 0] - A[0, 1]]) / 2


def radial_chart_feedback(R, w, gamma, mode='FxT'):
    """Reduced feedback for the radial chart (30) with law (42) ('FT') or (43) ('FxT'); attitude_torque.m branch."""
    I = np.eye(3)
    x = vee(2 * (R - I) @ np.linalg.inv(R + I))
    A = hat(x)
    L = I + A / 2
    M = I - A / 2
    W = hat(w)
    Q = L @ W @ M
    y = vee(Q)
    bc = vee((Q @ W @ M - L @ W @ Q) / 2)
    Bq = 1 + x @ x
    s = Bq ** ((gamma - 1) / 2)
    D = s * I + (gamma - 1) * s / Bq * np.outer(x, x)
    b = ((gamma - 1) * s / Bq * (2 * (x @ y) * y + (y @ y) * x)
         + (gamma - 1) * (gamma - 3) * s / Bq ** 2 * (x @ y) ** 2 * x)
    xi = s * x
    eta = D @ y
    v = -2 * sp(xi, .65 / 1.35) - 2.5 * sp(eta, .65)
    if mode == 'FxT':
        v = v - .8 * sp(xi, 1.35 / .65) - .8 * sp(eta, 1.35)
    return vee(np.linalg.solve(L, hat(np.linalg.solve(D, v - D @ bc - b))) @ np.linalg.inv(M))


def _reduced_feedback(R, w, J, name):
    I = np.eye(3)
    if name.startswith('FxT:'):
        return radial_chart_feedback(R, w, float(name[4:]), 'FxT')
    if name.startswith('FT:'):
        return radial_chart_feedback(R, w, float(name[3:]), 'FT')
    q0 = np.sqrt(max(0.0, 1 + np.trace(R))) / 2
    if q0 < 1e-6:
        return np.full(3, np.nan)
    q = vee(R) / (2 * q0)
    if name == 'Zou':
        q = q / (1 + q0)
        beta, a1 = 1.5, .7
        P = ((1 - q @ q) * I + 2 * hat(q) + 2 * np.outer(q, q)) / 4
        qd = P @ w
        wb = w + .1 * sp(q, beta)
        z = sp(wb, 1 / a1) + .5 ** (1 / a1) * q
        g = (1 + q @ q) / 4
        return (np.linalg.solve(J, -(2 * g + 2) * sp(z, .4) - (2 * g + 2) * sp(z, beta - 1 + a1))
                - .1 * beta * np.abs(q) ** (beta - 1) * qd)
    if name == 'Guan':
        e1, e2, a, k = 1e-4, 1e-5, .8, 1.4
        r = np.linalg.norm(q)
        p1 = .5 * (k * (2 - 2 * a) * e1 ** (2 * a - 4) + e2 * e1 ** (-3))
        p2 = e1 ** 2 + (k * e1 ** (2 * a - 2) + e2 / e1) / p1
        if r >= e1:
            mu = k * r ** (2 * a - 2) + e2 / r
            dm = k * (2 * a - 2) * r ** (2 * a - 4) - e2 * r ** (-3)
        else:
            mu = p1 * (p2 - r ** 2)
            dm = -2 * p1
        s = w + mu * q
        qd = .5 * (q0 * I + hat(q)) @ w
        q0d = -.5 * q @ w
        V = .01 * np.exp(.01 / q0 ** 2)
        return (-.5 * V ** (-.1) * sp(s, .8) - .5 * V * sp(s, 3)
                + .01 * q0d / q0 ** 3 * s - mu * qd - dm * (q @ qd) * q)
    raise ValueError(name)


def attitude_torque(R, Omega, Rd, wd, ud, J, controller, c=1.0):
    """Body torque (49) with the reduced feedback of `controller` scaled by Prop. 20. Port of attitude_torque.m."""
    Re = Rd.T @ R
    ad = Re.T @ wd
    we = Omega - ad
    ue = c ** 2 * _reduced_feedback(Re, we / c, J, controller)
    tau = np.cross(Omega, J @ Omega) + J @ (ue + Re.T @ ud - np.cross(we, ad))
    return tau, Re, we, ue


def expSO3(x):
    a = np.linalg.norm(x)
    X = hat(x)
    if a < 1e-4:
        s, d = 1 - a ** 2 / 6 + a ** 4 / 120, .5 - a ** 2 / 24 + a ** 4 / 720
    else:
        s, d = np.sin(a) / a, 2 * (np.sin(a / 2) / a) ** 2
    return np.eye(3) + s * X + d * X @ X


def benchmark_reference(t, s=1.0):
    """Reference of Sec. 8.2 (run_lie_studies.m), time-dilated by s: R_d(t) = exp(0.55 sin(0.8 s t) a^)."""
    a = np.array([1.0, -2.0, 1.0]) / np.sqrt(6)
    Rd = expSO3(.55 * np.sin(.8 * s * t) * a)
    wd = s * .44 * np.cos(.8 * s * t) * a
    ud = -s ** 2 * .352 * np.sin(.8 * s * t) * a
    return Rd, wd, ud


def attitude_error_deg(Re):
    return np.degrees(np.arccos(np.clip((np.trace(Re) - 1) / 2, -1, 1)))
