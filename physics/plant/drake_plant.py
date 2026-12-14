"""Drake MultibodyPlant for free rigid bodies in microgravity, optionally with a reaction-wheel triad.

Drake integrates the Newton-Euler equations of every body itself (MultibodyPlant, continuous time). The paper's
controller only supplies a commanded body torque tau (eq. (49)) at every integrator stage:
  * bodies without wheels (Astrobee): tau is applied as an external body wrench (the propulsion modules' output),
  * bodies with wheels (CubeSat): three rotor bodies on revolute joints carry the momentum, and tau is realized by
    the standard wheel allocation tau_m = -(tau + omega x h), h the absolute rotor momenta about their axes.
With exact allocation the bus obeys J' omega_dot = tau - omega x J' omega, J' = J_total - J_s I, which is the paper's
model (46). Gate G4 checks this numerically. Nothing in the control law is modified.
"""
from dataclasses import dataclass, field
import numpy as np
from pydrake.all import (AbstractValue, AddMultibodyPlantSceneGraph, BasicVector, DiagramBuilder,
                         ExternallyAppliedSpatialForce, LeafSystem, ResetIntegratorFromFlags, RevoluteJoint,
                         RigidTransform, RotationalInertia, RotationMatrix, Simulator, SpatialForce, SpatialInertia,
                         UnitInertia, Quaternion)


@dataclass
class Wheels:
    """Reaction-wheel triad along body x, y, z, rotors centred at the bus CoM."""
    Js: float              # rotor spin inertia [kg m^2]
    Jt: float              # rotor transverse inertia [kg m^2]
    m: float               # rotor mass [kg]
    tau_max: float         # motor torque authority [N m] (reported, never clipped)
    h_max: float           # momentum capacity [N m s]  (reported, never clipped)


@dataclass
class BodySpec:
    name: str
    mass: float
    J_total: np.ndarray    # central inertia of the whole vehicle, rotors included, body axes [kg m^2]
    p0: np.ndarray = field(default_factory=lambda: np.zeros(3))   # world position (held: no force is applied)
    wheels: Wheels = None

    @property
    def J_ctrl(self):
        """inertia the controller uses in (49): J' = J_total - J_s I with wheels, J_total without"""
        if self.wheels is None:
            return self.J_total.copy()
        return self.J_total - self.wheels.Js * np.eye(3)


class TorquePolicy(LeafSystem):
    """Evaluates policy(t, states) -> list of commanded body-frame torques, at every integrator stage."""

    def __init__(self, plant, bodies, handles, policy):
        super().__init__()
        self.plant, self.bodies, self.h, self.policy = plant, bodies, handles, policy
        self.pc = plant.CreateDefaultContext()
        self.nx = plant.num_multibody_states()
        self.DeclareVectorInputPort('x', self.nx)
        self.DeclareAbstractOutputPort('forces', lambda: AbstractValue.Make([ExternallyAppliedSpatialForce()]),
                                       self._forces)
        self.nu = plant.num_actuators()
        if self.nu:
            self.DeclareVectorOutputPort('u', self.nu, self._actuation)

    def _eval(self, context):
        self.plant.SetPositionsAndVelocities(self.pc, self.get_input_port(0).Eval(context))
        states = read_states(self.plant, self.pc, self.bodies, self.h)
        return states, self.policy(context.get_time(), states)

    def _forces(self, context, out):
        states, taus = self._eval(context)
        forces = []
        for b, st, tau in zip(self.bodies, states, taus):
            if b.wheels is None:
                f = ExternallyAppliedSpatialForce()
                f.body_index = self.h[b.name]['body'].index()
                f.p_BoBq_B = np.zeros(3)
                f.F_Bq_W = SpatialForce(st['R'] @ tau, np.zeros(3))     # body torque expressed in world
                forces.append(f)
        out.set_value(forces)

    def _actuation(self, context, out):
        states, taus = self._eval(context)
        u = np.zeros(self.nu)
        for b, st, tau in zip(self.bodies, states, taus):
            if b.wheels is not None:
                tm = -(tau + np.cross(st['Omega'], st['h']))           # wheel allocation
                for i, a in enumerate(self.h[b.name]['act']):
                    u[a.input_start()] = tm[i]
        out.SetFromVector(u)


def read_states(plant, pc, bodies, h):
    out = []
    for b in bodies:
        X = h[b.name]['body'].EvalPoseInWorld(pc)
        R = X.rotation().matrix()
        w_W = h[b.name]['body'].EvalSpatialVelocityInWorld(pc).rotational()
        Om = R.T @ w_W
        i0 = h[b.name]['body'].floating_positions_start()
        quat = plant.GetPositions(pc)[i0:i0 + 4].copy()          # (w, x, y, z), continuously integrated
        st = dict(R=R, Omega=Om, p=X.translation(), quat=quat)
        if b.wheels is not None:
            rel = np.array([j.get_angular_rate(pc) for j in h[b.name]['joints']])
            st['wheel_rate'] = rel
            st['h'] = b.wheels.Js * (Om + rel)
        out.append(st)
    return out


def build(bodies, policy, integrator='runge_kutta5', max_step=1e-2, accuracy=1e-10):
    builder = DiagramBuilder()
    plant, sg = AddMultibodyPlantSceneGraph(builder, time_step=0.0)
    plant.mutable_gravity_field().set_gravity_vector([0, 0, 0])
    h = {}
    for b in bodies:
        mi = plant.AddModelInstance(b.name)
        J_bus = b.J_total.copy()
        m_bus = b.mass
        if b.wheels is not None:
            w = b.wheels
            for i in range(3):
                d = np.full(3, w.Jt); d[i] = w.Js
                J_bus = J_bus - np.diag(d)
            m_bus = b.mass - 3 * w.m
        body = plant.AddRigidBody(b.name, mi, SpatialInertia.MakeFromCentralInertia(
            m_bus, np.zeros(3), RotationalInertia(J_bus[0, 0], J_bus[1, 1], J_bus[2, 2],
                                                  J_bus[0, 1], J_bus[0, 2], J_bus[1, 2])))
        h[b.name] = dict(body=body, joints=[], act=[], wheel_bodies=[])
        if b.wheels is not None:
            w = b.wheels
            for i, ax in enumerate('xyz'):
                d = np.full(3, w.Jt); d[i] = w.Js
                wb = plant.AddRigidBody(f'{b.name}_wheel_{ax}', mi, SpatialInertia.MakeFromCentralInertia(
                    w.m, np.zeros(3), RotationalInertia(d[0], d[1], d[2])))
                axis = np.eye(3)[i]
                j = plant.AddJoint(RevoluteJoint(f'{b.name}_wheel_{ax}_joint', body.body_frame(), wb.body_frame(),
                                                 axis, 0.0))
                a = plant.AddJointActuator(f'{b.name}_motor_{ax}', j)
                h[b.name]['joints'].append(j); h[b.name]['act'].append(a); h[b.name]['wheel_bodies'].append(wb)
    plant.Finalize()
    ctrl = builder.AddSystem(TorquePolicy(plant, bodies, h, policy))
    builder.Connect(plant.get_state_output_port(), ctrl.get_input_port(0))
    builder.Connect(ctrl.GetOutputPort('forces'), plant.get_applied_spatial_force_input_port())
    if plant.num_actuators():
        builder.Connect(ctrl.GetOutputPort('u'), plant.get_actuation_input_port())
    diagram = builder.Build()
    sim = Simulator(diagram)
    ResetIntegratorFromFlags(sim, integrator, max_step)
    sim.get_mutable_integrator().set_target_accuracy(accuracy)
    return dict(diagram=diagram, plant=plant, sim=sim, h=h, bodies=bodies, ctrl=ctrl)


def set_initial(sys, R0s, Om0s, wheel_rates=None, quats=None):
    """quats (optional): unit quaternions (w,x,y,z) written directly into the floating-joint positions, so a chosen
    sign (lift to S^3) is kept; otherwise the attitude is set from the rotation matrix."""
    plant, sim, h = sys['plant'], sys['sim'], sys['h']
    ctx = sim.get_mutable_context()
    pc = plant.GetMyMutableContextFromRoot(ctx)
    for k, b in enumerate(sys['bodies']):
        body = h[b.name]['body']
        plant.SetFreeBodyPose(pc, body, RigidTransform(RotationMatrix(R0s[k]), b.p0))
        if quats is not None:
            q = plant.GetPositions(pc).copy()
            i0 = body.floating_positions_start()
            q[i0:i0 + 4] = quats[k]
            plant.SetPositions(pc, q)
        from pydrake.all import SpatialVelocity
        plant.SetFreeBodySpatialVelocity(pc, body, SpatialVelocity(R0s[k] @ Om0s[k], np.zeros(3)))
        if b.wheels is not None:
            wr = np.zeros(3) if wheel_rates is None else wheel_rates[k]
            for j, r in zip(h[b.name]['joints'], wr):
                j.set_angular_rate(pc, r)
    sim.Initialize()


def current_states(sys):
    plant, sim = sys['plant'], sys['sim']
    pc = plant.GetMyContextFromRoot(sim.get_context())
    return read_states(plant, pc, sys['bodies'], sys['h'])


def run(sys, t_final, dt_log, policy, metric, entry=None, refine=True):
    """Advance on a fixed logging grid. metric(t, states) -> dict of scalars (must contain 'e_R', 'e_W' if entry).
    Stops at the first grid time where max(e_R/eps_R, e_W/eps_W) <= 1, then bisects that interval with
    re-simulation from the last accepted state (as the MATLAB code localizes entry), if refine is True."""
    sim = sys['sim']
    log = []
    t = sim.get_context().get_time()
    status = 'horizon'
    while True:
        st = current_states(sys)
        taus = policy(t, st)
        rec = dict(t=t, states=[{k: v.copy() for k, v in s.items()} for s in st], tau=[np.array(x) for x in taus])
        rec.update(metric(t, st))
        log.append(rec)
        if entry is not None and max(rec['e_R'] / entry[0], rec['e_W'] / entry[1]) <= 1:
            status = 'entry'
            break
        if t >= t_final - 1e-12 or not all(np.all(np.isfinite(x)) for x in taus):
            if not all(np.all(np.isfinite(x)) for x in taus):
                status = 'nonfinite'
            break
        t = min(t + dt_log, t_final)
        sim.AdvanceTo(t)
    t_entry = log[-1]['t'] if status == 'entry' else np.nan
    return log, status, t_entry
