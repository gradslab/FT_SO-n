"""SO(4) = (S^3 x S^3)/{+-1}: the manuscript's SO(4) model realized by two rigid bodies.

A pair of unit quaternions (p, q) defines R(p, q) in SO(4) by x -> p x conj(q) on H = R^4 (x = (w, x, y, z)).
If the bodies obey the quaternion kinematics p_dot = p (0, w1)/2 and q_dot = q (0, w2)/2 (body rates w1, w2),
then R_dot = R Omega^ with Omega^ = L((0, w1/2)) - Rr((0, w2/2)), which is skew. Its coordinates in the manuscript's
basis (skew_basis(4)) are Omega = M [w1; w2] for a fixed invertible 6x6 matrix M. Hence the reduced SO(4) model
R_dot = R Omega^, Omega_dot = u is exactly the two-body system with [w1_dot; w2_dot] = M^{-1} u, and each body's
torque follows from Euler's equation by the same input inversion as (49). The SO(4) feedback itself is
polynomial_chart_feedback (unchanged); this module only changes coordinates.
"""
import numpy as np
from son_control import skew_basis, vee_basis

B4 = skew_basis(4)


def Lm(p):
    w, x, y, z = p
    return np.array([[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]])


def Rm(q):
    w, x, y, z = q
    return np.array([[w, -x, -y, -z], [x, w, z, -y], [y, -z, w, x], [z, y, -x, w]])


def conj(q):
    return q * np.array([1, -1, -1, -1.0])


def R4(p, q):
    return Lm(p) @ Rm(conj(q))


def omega_hat(w1, w2):
    return Lm(np.r_[0, w1 / 2]) - Rm(np.r_[0, w2 / 2])


M = np.column_stack([vee_basis(omega_hat(*np.split(e, 2)), B4) for e in np.eye(6)])
Minv = np.linalg.inv(M)


def split(R):
    """(p, q) with R = R4(p, q), up to the joint sign. Uses the orthogonal basis L(e_k) Rr(e_l) of R^{4x4}."""
    E = np.eye(4)
    C = np.array([[np.sum(R * (Lm(E[k]) @ Rm(E[l]))) / 4 for l in range(4)] for k in range(4)])  # = p conj(q)^T
    U, S, Vt = np.linalg.svd(C)
    p, qc = U[:, 0] * np.sqrt(S[0]), Vt[0] * np.sqrt(S[0])
    p /= np.linalg.norm(p); qc /= np.linalg.norm(qc)
    if np.linalg.norm(R4(p, conj(qc)) - R) > 1e-9:
        qc = -qc
    return p, conj(qc)


def quat_to_R3(q):
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                     [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                     [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


def plane_angles(R):
    """rotation angles of R in its two invariant planes (radians, in [0, pi])"""
    ang = np.sort(np.abs(np.angle(np.linalg.eigvals(R))))
    return ang[0], ang[2]


def self_check(seed=0):
    rng = np.random.default_rng(seed)
    p, q = rng.normal(size=4), rng.normal(size=4)
    p /= np.linalg.norm(p); q /= np.linalg.norm(q)
    w1, w2 = rng.normal(size=3), rng.normal(size=3)
    R = R4(p, q)
    pd, qd = Lm(p) @ np.r_[0, w1] / 2, Lm(q) @ np.r_[0, w2] / 2
    Rdot = Lm(pd) @ Rm(conj(q)) + Lm(p) @ Rm(conj(qd))
    e1 = np.linalg.norm(R.T @ Rdot - omega_hat(w1, w2))
    p2, q2 = split(R)
    e2 = min(np.linalg.norm(p2 - p) + np.linalg.norm(q2 - q), np.linalg.norm(p2 + p) + np.linalg.norm(q2 + q))
    # body attitude of quaternion p is quat_to_R3(p); its rotation angle is 2 arccos|p_w|
    return dict(kinematics_err=e1, split_err=e2, cond_M=np.linalg.cond(M), M_scaled=np.allclose(M.T @ M, 0.5 * np.eye(6)))


if __name__ == '__main__':
    print(self_check())
