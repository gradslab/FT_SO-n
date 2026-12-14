"""Space scenery for the CubeSat renders: a procedural equirectangular star field (environment map) and a glTF
UV sphere textured with the NASA Blue Marble image (third_party/earth.png)."""
import os
import numpy as np
import trimesh
from PIL import Image, ImageFilter

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, 'textures'); os.makedirs(TEX, exist_ok=True)


def starfield(W=4096, H=2048, n=9000, seed=11):
    rng = np.random.default_rng(seed)
    img = np.zeros((H, W, 3))
    # faint Milky Way band along a tilted great circle
    lon = (np.arange(W) + 0.5) / W * 2 * np.pi - np.pi
    lat = np.pi / 2 - (np.arange(H) + 0.5) / H * np.pi
    LON, LAT = np.meshgrid(lon, lat)
    v = np.stack([np.cos(LAT) * np.cos(LON), np.cos(LAT) * np.sin(LON), np.sin(LAT)], -1)
    nrm = np.array([0.2, 0.55, 0.81]); nrm /= np.linalg.norm(nrm)
    band = np.exp(-(v @ nrm) ** 2 / 0.018)
    noise = np.asarray(Image.fromarray((rng.random((H // 16, W // 16)) * 255).astype(np.uint8)).resize(
        (W, H), Image.BICUBIC)) / 255.0
    img += 0.0 * noise[..., None] * band[..., None] * np.array([0.85, 0.85, 1.0])
    # stars, uniform on the sphere
    z = rng.uniform(-1, 1, n); ph = rng.uniform(-np.pi, np.pi, n)
    la = np.arcsin(z)
    xs = ((ph + np.pi) / (2 * np.pi) * W).astype(int) % W
    ys = ((np.pi / 2 - la) / np.pi * H).astype(int).clip(0, H - 1)
    mag = rng.pareto(2.2, n) * 0.25 + 0.15
    temp = rng.uniform(0, 1, n)
    col = np.stack([0.85 + 0.15 * temp, 0.88 + 0.06 * temp, 1.0 - 0.2 * temp], -1)
    for x, y, m, c in zip(xs, ys, mag, col):
        img[y, x] += np.minimum(m, 1.6) * c
        if m > 0.9:
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                img[(y + dy) % H, (x + dx) % W] += 0.35 * m * c
    out = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8)).filter(ImageFilter.GaussianBlur(0.4))
    p = os.path.join(TEX, 'starfield_equirect.png'); out.save(p)
    # Earth seen from a 500 km orbit, painted into the sky: angular radius asin(R/(R+h)) = 68 deg
    img = np.asarray(out).astype(float) / 255.0
    R, h = 6371.0, 500.0
    e_dir = np.array([-0.10, -0.156, -0.983]); e_dir /= np.linalg.norm(e_dir)        # nadir direction (world)
    c = R + h
    b = v @ e_dir                                                               # ray from satellite: t^2 - 2tc b + c^2-R^2
    disc = (c * b) ** 2 - (c * c - R * R)
    hit = (disc > 0) & (b > 0)
    t = c * b - np.sqrt(np.where(hit, disc, 0))
    P = t[..., None] * v - c * e_dir                                            # point on Earth, Earth-centred
    n = P / R
    sun = np.array([0.35, 0.85, 0.40]); sun /= np.linalg.norm(sun)              # direction TO the sun
    # Earth-fixed frame: north = world z projected, so continents sit naturally
    north = np.array([0.0, 0.0, 1.0]) - (np.array([0.0, 0.0, 1.0]) @ e_dir) * e_dir; north /= np.linalg.norm(north)
    east = np.cross(north, -e_dir)
    up = -e_dir
    lat_e = np.arcsin(np.clip(n @ north, -1, 1))
    lon_e = np.arctan2(n @ east, n @ up) + 0.6
    tex = np.asarray(Image.open(os.path.join(HERE, 'third_party', 'earth.png')).convert('RGB')).astype(float) / 255
    th, tw = tex.shape[:2]
    tx = (((lon_e + np.pi) / (2 * np.pi)) % 1.0 * (tw - 1)).astype(int)
    ty = ((np.pi / 2 - lat_e) / np.pi * (th - 1)).astype(int).clip(0, th - 1)
    col = tex[ty, tx]
    lam = np.clip(n @ sun, 0, 1)
    shade = 0.04 + 1.05 * lam ** 0.8
    view = np.clip(-(n * v).sum(-1), 0, 1)                                      # grazing near the limb
    rim = np.exp(-view / 0.12)
    earth = col * shade[..., None] * (1 - 0.45 * rim[..., None]) + rim[..., None] * np.array([0.25, 0.45, 0.9]) * (0.3 + lam[..., None])
    img = np.where(hit[..., None], earth, img)
    # thin atmosphere glow just above the limb
    ang = np.arccos(np.clip(b, -1, 1)); lim = np.arcsin(R / c)
    glow = np.exp(-np.clip(ang - lim, 0, None) / 0.012) * (~hit)
    img = img + glow[..., None] * np.array([0.25, 0.5, 1.0]) * 0.55
    out = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8))
    p = os.path.join(TEX, 'space_leo_equirect.png'); out.save(p)
    return p


def earth_sphere(n_lat=128, n_lon=256):
    lat = np.linspace(np.pi / 2, -np.pi / 2, n_lat + 1)
    lon = np.linspace(-np.pi, np.pi, n_lon + 1)
    V, UV = [], []
    for i, a in enumerate(lat):
        for j, b in enumerate(lon):
            V.append([np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)])
            UV.append([j / n_lon, 1 - i / n_lat])
    V, UV = np.array(V), np.array(UV)
    F = []
    for i in range(n_lat):
        for j in range(n_lon):
            a, b = i * (n_lon + 1) + j, i * (n_lon + 1) + j + 1
            c, d = a + n_lon + 1, b + n_lon + 1
            F += [[a, c, b], [b, c, d]]
    tex = Image.open(os.path.join(HERE, 'third_party', 'earth.png')).convert('RGB').resize((4096, 2048))
    mat = trimesh.visual.material.PBRMaterial(baseColorTexture=tex, metallicFactor=0.0, roughnessFactor=0.9)
    m = trimesh.Trimesh(V, np.array(F)[:, ::-1], vertex_normals=V, process=False,
                        visual=trimesh.visual.TextureVisuals(uv=UV, material=mat))
    sc = trimesh.Scene(m)
    sc.apply_transform(np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 1.0]]))
    out = os.path.join(HERE, 'gltf', 'earth'); os.makedirs(out, exist_ok=True)
    for fn, data in sc.export(file_type='gltf', include_normals=True).items():
        open(os.path.join(out, 'earth.gltf' if fn.endswith('.gltf') else fn), 'wb').write(
            data if isinstance(data, (bytes, bytearray)) else data.encode())
    return os.path.join(out, 'earth.gltf')


if __name__ == '__main__':
    print(starfield()); print(earth_sphere())
