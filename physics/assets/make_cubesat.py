"""3U CubeSat with deployed solar wings, as one glTF for Drake, plus its mass properties.

Bus: NASA 3D Resources 'CubeSat - MiRaTA' (NASA/Christopher R. Meaney), decoded to OBJ parts in the earlier
project (assets/third_party/nasa_mirata), 10 x 8.5 x 34 cm, long axis = body z.
Wings: two double-deployable wings hinged on the +y face edges, each two 3U panels (83 x 326 x 1.6 mm, 147 g, the
mass EnduroSat lists for its 3U solar panel), cells facing +y. Four UHF tape antennas (170 mm) on the -z face.
Everything except the NASA bus mesh is generated here, with procedural textures (no third-party imagery).

Mass properties (stated modelling configuration, printed and written to cubesat_params.json):
  bus 4.000 kg uniform 0.10 x 0.10 x 0.34 m prism (CubeSat Design Spec 3U envelope; wheels included),
  4 panels x 0.147 kg thin plates at their deployed positions, antennas neglected.
The body frame of the dynamics is the system centre of mass, so the visual mesh is shifted by -p_cm.
"""
import json, os
import numpy as np
import trimesh
from PIL import Image, ImageDraw, ImageFilter

HERE = os.path.dirname(os.path.abspath(__file__))
MI = os.path.join(HERE, 'third_party', 'nasa_mirata')
OUT = os.path.join(HERE, 'gltf', 'cubesat_3u_deployed')
TEX = os.path.join(HERE, 'textures'); os.makedirs(TEX, exist_ok=True)

BUS = dict(m=4.0, a=0.10, b=0.10, c=0.34)
PANEL = dict(m=0.147, w=0.083, L=0.326, t=0.0016, gap=0.004)
Y_FACE = 0.0425                      # +y face of the bus mesh
HALF_X = 0.050

LOOK = {'solar': (0.25, 0.30), 'gold': (0.95, 0.30), 'metal': (0.85, 0.35), 'copper': (0.9, 0.35), 'dark': (0.1, 0.6)}


def pbr(rgba, metal, rough, tex=None):
    kw = dict(metallicFactor=metal, roughnessFactor=rough)
    if tex is not None:
        kw['baseColorTexture'] = tex
    else:
        kw['baseColorFactor'] = [int(255 * x) for x in rgba]
    return trimesh.visual.material.PBRMaterial(**kw)


def cell_texture(W=1024, H=4096, seed=3):
    """Front face of a 3U panel: 7 triple-junction cells (cropped corners, fingers, busbars), on dark PCB."""
    rng = np.random.default_rng(seed)
    im = Image.new('RGB', (W, H), (22, 24, 30))
    d = ImageDraw.Draw(im)
    n, mx, my, g = 7, int(0.045 * W), int(0.03 * H), int(0.012 * H)
    ch = (H - 2 * my - (n - 1) * g) // n
    cw = W - 2 * mx
    for k in range(n):
        x0, y0 = mx, my + k * (ch + g)
        x1, y1 = x0 + cw, y0 + ch
        cut = int(0.09 * cw)
        poly = [(x0 + cut, y0), (x1 - cut, y0), (x1, y0 + cut), (x1, y1), (x0, y1), (x0, y0 + cut)]
        base = np.array([34, 38, 96]) + rng.integers(-4, 5, 3)
        d.polygon(poly, fill=tuple(int(v) for v in base))
        for yy in range(y0 + 10, y1 - 6, 14):                    # fingers
            d.line([(x0 + 6, yy), (x1 - 6, yy)], fill=(120, 124, 150), width=1)
        for xx in (x0 + int(0.25 * cw), x0 + int(0.75 * cw)):    # busbars
            d.line([(xx, y0 + 4), (xx, y1 - 4)], fill=(205, 205, 212), width=7)
        if k < n - 1:                                           # gold interconnects
            for xx in (x0 + int(0.25 * cw), x0 + int(0.75 * cw)):
                d.rectangle([xx - 14, y1 - 2, xx + 14, y1 + g + 2], fill=(196, 160, 72))
    d.rectangle([4, 4, W - 5, H - 5], outline=(210, 210, 210), width=3)
    arr = np.asarray(im).astype(float)
    arr += rng.normal(0, 2.0, arr.shape)                        # faint cover-glass grain
    return Image.fromarray(np.clip(arr, 0, 255).astype(np.uint8)).filter(ImageFilter.GaussianBlur(0.6))


def back_texture(W=512, H=2048, seed=4):
    rng = np.random.default_rng(seed)
    im = Image.new('RGB', (W, H), (38, 44, 40))
    d = ImageDraw.Draw(im)
    for _ in range(140):
        x, y = rng.integers(20, W - 20), rng.integers(20, H - 20)
        d.rectangle([x, y, x + rng.integers(4, 14), y + rng.integers(4, 14)], fill=(176, 150, 80))
    for k in range(9):
        y = int((k + 0.5) * H / 9)
        d.line([(24, y), (W - 24, y)], fill=(60, 70, 62), width=3)
    d.rectangle([3, 3, W - 4, H - 4], outline=(200, 200, 190), width=3)
    return im


def panel_mesh(x0, x1, z0, z1, y, t, front, back):
    """thin panel, front face +y textured with cells, back face -y with PCB, edges FR4."""
    meshes = []
    yf, yb = y + t / 2, y - t / 2
    V = np.array([[x0, yf, z0], [x1, yf, z0], [x1, yf, z1], [x0, yf, z1]])
    uv = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    F = np.array([[0, 2, 1], [0, 3, 2]])      # normal +y
    meshes.append(trimesh.Trimesh(V, F, vertex_normals=np.tile([0, 1, 0], (4, 1)), process=False,
                                  visual=trimesh.visual.TextureVisuals(uv=uv, material=pbr(None, 0.25, 0.12, front))))
    V = np.array([[x0, yb, z0], [x1, yb, z0], [x1, yb, z1], [x0, yb, z1]])
    F = np.array([[0, 1, 2], [0, 2, 3]])      # normal -y
    meshes.append(trimesh.Trimesh(V, F, vertex_normals=np.tile([0, -1, 0], (4, 1)), process=False,
                                  visual=trimesh.visual.TextureVisuals(uv=uv, material=pbr(None, 0.1, 0.7, back))))
    edge = trimesh.creation.box(extents=[x1 - x0, t * 0.98, z1 - z0])
    edge.apply_translation([(x0 + x1) / 2, y, (z0 + z1) / 2])
    edge.visual = trimesh.visual.TextureVisuals(material=pbr((0.72, 0.62, 0.42, 1), 0.0, 0.8))
    meshes.append(edge)
    return meshes


def hinge(x, y, z0, z1):
    out = []
    for zc in (z0 + 0.04, (z0 + z1) / 2, z1 - 0.04):
        h = trimesh.creation.cylinder(radius=0.0028, height=0.03, sections=20)
        h.apply_translation([x, y, zc])
        h.visual = trimesh.visual.TextureVisuals(material=pbr((0.78, 0.78, 0.80, 1), 0.9, 0.3))
        out.append(h)
    return out


def build():
    sc = trimesh.Scene()
    parts = json.load(open(os.path.join(MI, 'parts.json')))['parts']
    for p in parts:
        m = trimesh.load(os.path.join(MI, p['file']), force='mesh')
        metal, rough = LOOK[p['kind']]
        m.visual = trimesh.visual.TextureVisuals(material=pbr(p['rgba'], metal, rough))
        sc.add_geometry(m)
    front, back = cell_texture(), back_texture()
    front.save(os.path.join(TEX, 'solar_front.png')); back.save(os.path.join(TEX, 'solar_back.png'))
    P = PANEL
    y = Y_FACE + P['t'] / 2 + 0.0005
    z0, z1 = -P['L'] / 2, P['L'] / 2
    centers = []
    for s in (+1, -1):
        xa = HALF_X + P['gap']
        for k in range(2):
            xi, xo = xa + k * (P['w'] + P['gap']), xa + k * (P['w'] + P['gap']) + P['w']
            lo, hi = (xi, xo) if s > 0 else (-xo, -xi)
            for m in panel_mesh(lo, hi, z0, z1, y, P['t'], front, back):
                sc.add_geometry(m)
            centers.append(np.array([(lo + hi) / 2, y, 0.0]))
            for mm in hinge(s * (xi - P['gap'] / 2), y, z0, z1):
                sc.add_geometry(mm)
    for ang in (0, 90, 180, 270):                      # UHF turnstile tape antennas on the -z face
        a = np.radians(ang + 45)
        ant = trimesh.creation.box(extents=[0.17, 0.0035, 0.0006])
        R = trimesh.transformations.rotation_matrix(a, [0, 0, 1])
        ant.apply_translation([0.17 / 2 + 0.035, 0, 0]); ant.apply_transform(R)
        ant.apply_translation([0, 0, -0.171])
        ant.visual = trimesh.visual.TextureVisuals(material=pbr((0.86, 0.86, 0.84, 1), 0.95, 0.25))
        sc.add_geometry(ant)
    # mass properties
    B, mP = BUS, P['m']
    m_tot = B['m'] + 4 * mP
    p_cm = sum(mP * c for c in centers) / m_tot
    Jb = B['m'] / 12 * np.diag([B['b'] ** 2 + B['c'] ** 2, B['a'] ** 2 + B['c'] ** 2, B['a'] ** 2 + B['b'] ** 2])
    J = Jb + B['m'] * ((p_cm @ p_cm) * np.eye(3) - np.outer(p_cm, p_cm))
    Jp = mP / 12 * np.diag([P['L'] ** 2, P['w'] ** 2 + P['L'] ** 2, P['w'] ** 2])
    for c in centers:
        d = c - p_cm
        J = J + Jp + mP * ((d @ d) * np.eye(3) - np.outer(d, d))
    J[np.abs(J) < 1e-12] = 0.0
    sc.apply_translation(-p_cm)
    # glTF is y-up and Drake converts y-up to z-up on load: store z-up geometry as (x, z, -y)
    sc.apply_transform(np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 1.0]]))
    os.makedirs(OUT, exist_ok=True)
    for fn, data in sc.export(file_type='gltf', include_normals=True).items():
        out = os.path.join(OUT, 'cubesat_3u_deployed.gltf' if fn.endswith('.gltf') else fn)
        open(out, 'wb').write(data if isinstance(data, (bytes, bytearray)) else data.encode())
    params = dict(mass_kg=m_tot, J_total_kgm2=J.tolist(), p_cm_in_bus_frame_m=p_cm.tolist(),
                  span_m=2 * (HALF_X + 2 * (P['w'] + P['gap'])), bus=B, panel=P,
                  wheels=dict(model='CubeSpace CubeWheel Medium (brochure 2016-01)', tau_max_Nm=1.0e-3,
                              h_max_Nms=1.0e-2, max_speed_rpm=6000, mass_kg=0.130,
                              Js_kgm2=1.0e-2 / (6000 * 2 * np.pi / 60)))
    json.dump(params, open(os.path.join(HERE, 'cubesat_params.json'), 'w'), indent=1)
    return params


if __name__ == '__main__':
    print(json.dumps(build(), indent=1))
