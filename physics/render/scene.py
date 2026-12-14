"""Offline photorealistic rendering with Drake's VTK render engine (PBR, glTF, environment map, shadows).

A render-only diagram holds one free body per vehicle (plus static scenery) so that a logged configuration
can be posed exactly and drawn by an RgbdSensor. Physics is never integrated here: the poses come from the
Drake simulation logs written by the experiments.
"""
import os
import numpy as np
from pydrake.all import (AddMultibodyPlantSceneGraph, CameraInfo, ClippingRange, ColorRenderCamera, DepthRange,
                         DepthRenderCamera, DiagramBuilder, EnvironmentMap, EquirectangularMap, IllustrationProperties,
                         LightParameter, MakeRenderEngineVtk, Mesh, PerceptionProperties, RenderCameraCore,
                         RenderEngineVtkParams, RenderLabel, RgbdSensor, RigidTransform, RotationMatrix, Rgba,
                         SpatialInertia, UnitInertia, Sphere, Cylinder, Box, GeometryInstance)

SIM = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ASSETS = os.path.join(SIM, 'assets')


def look_at(eye, target, up=(0, 0, 1.0)):
    """Drake camera pose: +z forward, +x right, +y down."""
    eye, target = np.asarray(eye, float), np.asarray(target, float)
    fwd = target - eye; fwd /= np.linalg.norm(fwd)
    right = np.cross(fwd, np.asarray(up, float)); right /= np.linalg.norm(right)
    down = np.cross(fwd, right)
    return RigidTransform(RotationMatrix(np.c_[right, down, fwd]), eye)


def light(kind, intensity, color=(1, 1, 1), direction=None, position=None, frame='world', atten=None, cone=None):
    L = LightParameter()
    L.type = kind; L.intensity = intensity; L.frame = frame
    L.color = Rgba(*color, 1.0)
    if direction is not None:
        L.direction = list(direction)
    if position is not None:
        L.position = list(position)
    if atten is not None:
        L.attenuation_values = list(atten)
    if cone is not None:
        L.cone_angle = cone
    return L


class Scene:
    def __init__(self, width=1280, height=720, fov_y_deg=40.0, env_map=None, lights=(), exposure=None,
                 shadows=True, near=0.05, far=200.0):
        self.builder = DiagramBuilder()
        self.plant, self.sg = AddMultibodyPlantSceneGraph(self.builder, time_step=0.0)
        self.W, self.H, self.fov = width, height, fov_y_deg
        p = RenderEngineVtkParams()
        p.lights = list(lights)
        if env_map is not None:
            p.environment_map = EnvironmentMap(skybox=True, texture=EquirectangularMap(path=env_map))
        p.force_to_pbr = True
        p.cast_shadows = shadows
        p.shadow_map_size = 4096
        if exposure is not None:
            p.exposure = exposure
        self.sg.AddRenderer('vtk', MakeRenderEngineVtk(p))
        self.near, self.far = near, far
        self.bodies = {}
        self._label = 1

    def _props(self, rgba=None):
        ill = IllustrationProperties()
        per = PerceptionProperties()
        per.AddProperty('label', 'id', RenderLabel(self._label)); self._label += 1
        if rgba is not None:
            for pr in (ill, per):
                pr.AddProperty('phong', 'diffuse', Rgba(*rgba))
        return ill, per

    def add_body(self, name):
        b = self.plant.AddRigidBody(name, SpatialInertia(1.0, np.zeros(3), UnitInertia(1, 1, 1)))
        self.bodies[name] = b
        return b

    def add_visual(self, body, shape, name, X=RigidTransform(), rgba=None):
        """shape: drake Shape. body None -> world (static scenery)."""
        b = self.plant.world_body() if body is None else body
        ill, per = self._props(rgba)
        gi = GeometryInstance(X, shape, name)
        gi.set_illustration_properties(ill)
        gi.set_perception_properties(per)
        return self.plant.RegisterVisualGeometry(b, gi)

    def finalize(self, X_WC_init):
        self.plant.Finalize()
        core = RenderCameraCore('vtk', CameraInfo(self.W, self.H, np.radians(self.fov)),
                                ClippingRange(self.near, self.far), RigidTransform())
        self.sensor = self.builder.AddSystem(RgbdSensor(
            SceneGraph_world_id(self.sg), X_WC_init, ColorRenderCamera(core, False),
            DepthRenderCamera(core, DepthRange(self.near, self.far * 0.99))))
        self.builder.Connect(self.sg.get_query_output_port(), self.sensor.query_object_input_port())
        self.diagram = self.builder.Build()
        self.ctx = self.diagram.CreateDefaultContext()
        self.pc = self.plant.GetMyMutableContextFromRoot(self.ctx)
        self.sc = self.sensor.GetMyMutableContextFromRoot(self.ctx)

    def pose(self, name, R, p):
        self.plant.SetFreeBodyPose(self.pc, self.bodies[name], RigidTransform(RotationMatrix(R), p))

    def render(self, X_WC):
        self.sensor.SetX_PB(self.sc, X_WC)
        img = self.sensor.color_image_output_port().Eval(self.sc)
        return np.array(img.data)[:, :, :3].copy()


def SceneGraph_world_id(sg):
    return sg.world_frame_id()


def gltf(path, scale=1.0):
    return Mesh(path, scale)
