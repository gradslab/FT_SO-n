"""Convert NASA Astrobee media (COLLADA, Apache-2.0, nasa/astrobee_media) to glTF for Drake's VTK renderer.

The free-flyer is assembled exactly as description/urdf/model.urdf.xacro does: body.dae, port PMC (pmc, pmc_bumper,
pmc_skin_<name>) at identity, starboard PMC at rpy = (0, pi, pi). One glTF per skin (bumble, honey).
The ISS modules are placed at the origins listed in astrobee_iss/urdf/model.urdf (world frame of the simulator).
"""
import os, re
import numpy as np
import trimesh
from trimesh.transformations import euler_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
TP = os.path.join(HERE, 'third_party')
OUT = os.path.join(HERE, 'gltf')


def export(scene, folder, name):
    os.makedirs(folder, exist_ok=True)
    # glTF is y-up and Drake converts y-up to z-up on load: store z-up geometry as (x, z, -y)
    scene = scene.copy()
    scene.apply_transform(np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 1.0]]))
    files = scene.export(file_type='gltf', include_normals=True)
    for fn, data in files.items():
        out = os.path.join(folder, name + '.gltf' if fn.endswith('.gltf') else fn)
        open(out, 'wb').write(data if isinstance(data, (bytes, bytearray)) else data.encode())
    return os.path.join(folder, name + '.gltf')


def add(scene, path, T, two_sided=False):
    """Load a COLLADA file with pycollada (keeps the diffuse texture chain that trimesh drops) into trimesh."""
    import collada
    from PIL import Image
    c = collada.Collada(path, ignore=[collada.common.DaeUnsupportedError, collada.common.DaeBrokenRefError])
    for bg in c.scene.objects('geometry'):
        for prim in bg.primitives():
            if not isinstance(prim, collada.triangleset.BoundTriangleSet) or len(prim) == 0:
                continue
            V = prim.vertex[prim.vertex_index].reshape(-1, 3)
            Vh = np.c_[V, np.ones(len(V))] @ T.T
            F = np.arange(len(V)).reshape(-1, 3)
            N = None
            if prim.normal is not None and prim.normal_index is not None:
                N = prim.normal[prim.normal_index].reshape(-1, 3) @ T[:3, :3].T
            eff = prim.material.effect if prim.material is not None else None
            diff = getattr(eff, 'diffuse', None)
            img, color = None, [0.8, 0.8, 0.8, 1.0]
            if isinstance(diff, collada.material.Map):
                try:
                    img = diff.sampler.surface.image.pilimage
                except Exception:
                    img = None
            elif diff is not None:
                color = list(diff)[:4] + [1.0] * (4 - len(list(diff)[:4]))
            uv = None
            if img is not None and len(prim.texcoordset):
                uv = prim.texcoordset[0][prim.texcoord_indexset[0]].reshape(-1, 2)
            if img is not None and uv is not None:
                mat = trimesh.visual.material.PBRMaterial(baseColorTexture=img.convert('RGB'), metallicFactor=0.0,
                                                          roughnessFactor=0.75)
                vis = trimesh.visual.TextureVisuals(uv=uv, material=mat)
            else:
                mat = trimesh.visual.material.PBRMaterial(baseColorFactor=[int(255 * min(1, max(0, x))) for x in color],
                                                          metallicFactor=0.0, roughnessFactor=0.6)
                vis = trimesh.visual.TextureVisuals(material=mat)
            m = trimesh.Trimesh(vertices=Vh[:, :3], faces=F, vertex_normals=N, visual=vis, process=False)
            scene.add_geometry(m)
            if two_sided:   # interior views: add the reversed faces so back-face culling keeps the walls
                m2 = trimesh.Trimesh(vertices=Vh[:, :3], faces=F[:, ::-1], vertex_normals=None if N is None else -N,
                                     visual=vis.copy(), process=False)
                scene.add_geometry(m2)


def astrobee(skin):
    m = os.path.join(TP, 'astrobee_freeflyer', 'meshes')
    sc = trimesh.Scene()
    I = np.eye(4)
    S = euler_matrix(0, np.pi, np.pi, 'sxyz')
    for f in ('body.dae',):
        add(sc, os.path.join(m, f), I)
    for T in (I, S):
        for f in ('pmc.dae', 'pmc_bumper.dae', f'pmc_skin_{skin}.dae'):
            add(sc, os.path.join(m, f), T)
    return export(sc, os.path.join(OUT, f'astrobee_{skin}'), f'astrobee_{skin}')


def iss_module(name):
    urdf = open(os.path.join(TP, 'astrobee_iss', 'urdf', 'model.urdf')).read()
    blk = re.search(r'<visual name="iss_%s_visual">\s*<origin xyz="([^"]+)"' % name, urdf)
    xyz = np.array([float(v) for v in blk.group(1).split()])
    sc = trimesh.Scene()
    T = np.eye(4); T[:3, 3] = xyz
    add(sc, os.path.join(TP, 'astrobee_iss', 'meshes', f'{name}.dae'), T, two_sided=True)
    return export(sc, os.path.join(OUT, f'iss_{name}'), f'iss_{name}'), xyz


if __name__ == '__main__':
    for skin in ('bumble', 'honey'):
        print(astrobee(skin))
    for mod in ('jpm',):
        print(iss_module(mod))
