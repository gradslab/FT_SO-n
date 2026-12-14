"""Physical platforms. Every number is read from a cited source or computed from the stated geometry.

CubeSat (3U, deployed wings): mass properties from assets/make_cubesat.py (assets/cubesat_params.json).
  Reaction wheels: CubeSpace CubeWheel Medium (CubeSpace product brochure, 2016-01):
  max torque 1.0 mNm, momentum 10 mNms at 6000 rpm, 130 g. Rotor spin inertia Js = 10 mNms / 6000 rpm.
  The rotor is modelled as a 20 mm radius disc of that inertia (m = 2 Js / r^2); the rest of the 130 g is bus.
Astrobee (NASA free-flyer on the ISS): mass 9.0877 kg and inertia diag(0.1454, 0.1366, 0.1594) kg m^2 from
  nasa/astrobee description/urdf/model.urdf.xacro (inertial_link). Propulsion envelope: the ISS 'nominal' flight
  mode of astrobee/config/worlds/iss.config, hard_limit_omega = 0.1745 rad/s, hard_limit_alpha = 0.1745 rad/s^2.
"""
import json, os
import numpy as np
import sys
SIM = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(SIM, 'controller'), os.path.join(SIM, 'plant')]
import drake_plant as D

_cp = json.load(open(os.path.join(SIM, 'assets', 'cubesat_params.json')))
JS = _cp['wheels']['Js_kgm2']
R_ROTOR, H_ROTOR = 0.02, 0.01
M_ROTOR = 2 * JS / R_ROTOR ** 2
JT = M_ROTOR * (3 * R_ROTOR ** 2 + H_ROTOR ** 2) / 12

CUBEWHEEL = D.Wheels(Js=JS, Jt=JT, m=M_ROTOR, tau_max=_cp['wheels']['tau_max_Nm'], h_max=_cp['wheels']['h_max_Nms'])
CUBESAT_MASS = _cp['mass_kg']
CUBESAT_J = np.array(_cp['J_total_kgm2'])


def cubesat(name, p0=(0, 0, 0)):
    return D.BodySpec(name, CUBESAT_MASS, CUBESAT_J, p0=np.array(p0, float), wheels=CUBEWHEEL)


ASTROBEE_MASS = 9.0877
ASTROBEE_J = np.diag([0.1454, 0.1366, 0.1594])
ASTROBEE_OMEGA_MAX = 0.1745
ASTROBEE_ALPHA_MAX = 0.1745
ISS_JPM_CENTER = np.array([15.0, -2.33, 5.2])


def astrobee(name, p0=ISS_JPM_CENTER):
    return D.BodySpec(name, ASTROBEE_MASS, ASTROBEE_J, p0=np.array(p0, float))


SOURCES = {
    'cubesat_bus': 'NASA 3D Resources, CubeSat - MiRaTA (NASA/Christopher R. Meaney); 3U envelope, CubeSat Design Spec Rev 14.1',
    'cubesat_panels': 'EnduroSat 3U solar panel mass 147 g (product page); 83 x 326 x 1.6 mm panel',
    'cubesat_wheels': 'CubeSpace CubeWheel Medium brochure (2016-01): 1.0 mNm, 10 mNms @ 6000 rpm, 130 g',
    'astrobee_mass': 'nasa/astrobee description/description/urdf/model.urdf.xacro, inertial_link',
    'astrobee_limits': 'nasa/astrobee astrobee/config/worlds/iss.config, flight mode "nominal"',
    'astrobee_meshes': 'nasa/astrobee_media (Apache-2.0): astrobee_freeflyer, astrobee_iss (JPM, IGOAL ISS interior)',
}
