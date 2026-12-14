"""Render labelled GIF/MP4 animations of the Drake experiments (results/experiments/*.pkl).

The poses in every frame are read from the Drake simulation logs; the renderer never integrates anything.
Usage: python render/make_gifs.py [E1 E2 E2s E3 E4b0 E4b4 hero] [--fast]
"""
import os, pickle, shutil, subprocess, sys, tempfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image, ImageDraw, ImageFont
HERE = os.path.dirname(os.path.abspath(__file__)); SIM = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(SIM, 'controller'), os.path.join(SIM, 'experiments')]
from scene import Scene, look_at, light, gltf, ASSETS
from pydrake.all import RigidTransform, RotationMatrix, Cylinder, Sphere
import son_control as C

EXP = os.path.join(SIM, 'results', 'experiments')
OUTD = os.path.join(SIM, 'results', 'gifs'); os.makedirs(OUTD, exist_ok=True)
A = ASSETS + '/gltf/'
FAST = '--fast' in sys.argv
W, H = (640, 360) if FAST else (1280, 720)
FPS, PLAY_S, HOLD_S = 15, 16.0, 2.5
FONT = '/System/Library/Fonts/HelveticaNeue.ttc'
MONO = '/System/Library/Fonts/Menlo.ttc'


def font(sz, mono=False, bold=False):
    px = int(sz * W / 1280)
    if os.path.exists(MONO if mono else FONT):                 # macOS system fonts (used for the published GIFs)
        return ImageFont.truetype(MONO if mono else FONT, px, index=1 if bold else 0)
    import matplotlib                                          # elsewhere: the DejaVu fonts shipped with matplotlib
    name = 'DejaVuSansMono' if mono else 'DejaVuSans'
    return ImageFont.truetype(os.path.join(matplotlib.get_data_path(), 'fonts', 'ttf',
                                           name + ('-Bold' if bold else '') + '.ttf'), px)


AXC = [(0.92, 0.18, 0.15), (0.20, 0.82, 0.25), (0.25, 0.45, 1.0)]
COLORS = ['#4FC3F7', '#FFB74D', '#81C784', '#F06292']


def add_triad(S, body, L, r, alpha, name, origin=np.zeros(3)):
    for i in range(3):
        ax = np.eye(3)[i]
        Rz = RotationMatrix.MakeFromOneVector(ax, 2)
        S.add_visual(body, Cylinder(r, L), f'{name}_ax{i}', X=RigidTransform(Rz, origin + ax * L / 2),
                     rgba=(*AXC[i], alpha))
        S.add_visual(body, Sphere(r * 2.2), f'{name}_tip{i}', X=RigidTransform(origin + ax * L), rgba=(*AXC[i], alpha))


def project(X_WC, p_W, fov_deg):
    X = X_WC.inverse().multiply(np.asarray(p_W, float))
    f = (H / 2) / np.tan(np.radians(fov_deg) / 2)
    return W / 2 + f * X[0] / X[2], H / 2 + f * X[1] / X[2]


# ------------------------------------------------------------------ HUD primitives
class HUD:
    def __init__(self, img):
        self.base = Image.fromarray(img).convert('RGBA')
        self.ov = Image.new('RGBA', self.base.size, (0, 0, 0, 0))
        self.d = ImageDraw.Draw(self.ov)

    def box(self, xy, fill=(8, 12, 20, 170), r=10):
        self.d.rounded_rectangle([int(v) for v in xy], radius=int(r * W / 1280), fill=fill)

    def text(self, xy, s, sz=18, col=(235, 238, 245, 255), mono=False, bold=False, anchor='la'):
        self.d.text((int(xy[0]), int(xy[1])), s, font=font(sz, mono, bold), fill=col, anchor=anchor)

    def bar(self, x, y, w, h, frac, col, label):
        self.d.rectangle([x, y, x + w, y + h], outline=(200, 200, 210, 200), width=1)
        f = float(np.clip(frac, 0, 1))
        c = col if frac < 0.8 + 1e-9 else (255, 90, 80, 255)
        self.d.rectangle([x + 1, y + 1, x + 1 + (w - 2) * f, y + h - 1], fill=c)
        self.d.line([x + w * 0.8, y - 2, x + w * 0.8, y + h + 2], fill=(255, 255, 255, 200), width=1)
        self.text((x + w + 8 * W / 1280, y - 3 * W / 1280), label, 14, mono=True)

    def paste(self, im, xy):
        self.ov.alpha_composite(im, (int(xy[0]), int(xy[1])))

    def done(self):
        return np.asarray(Image.alpha_composite(self.base, self.ov).convert('RGB'))


def make_plot(series, t_end, ylab1, ylab2, eps_line=None, entry_marks=(), size=(430, 310), ylim1=None):
    """series: list of dict(t, y1, y2, label, color). Returns (RGBA image, mapper(ax_index, t, y) -> px)."""
    dpi = 100
    fw, fh = size[0] * W / 1280 / dpi, size[1] * W / 1280 / dpi
    fig, axs = plt.subplots(2, 1, figsize=(fw, fh), dpi=dpi, sharex=True)
    fig.patch.set_alpha(0.0)
    for a in axs:
        a.set_facecolor((0.04, 0.06, 0.1, 0.75))
        for sp in a.spines.values():
            sp.set_color('#8899aa')
        a.tick_params(colors='#dde3ea', labelsize=7 * W / 1280 + 0.5)
        a.grid(alpha=0.18)
    for s in series:
        lw, al = s.get('lw', 1.4), s.get('alpha', 1.0)
        axs[0].semilogy(s['t'], np.maximum(s['y1'], 1e-4), color=s['color'], lw=lw, alpha=al, label=s['label'])
        axs[1].plot(s['t'], s['y2'], color=s['color'], lw=lw * 0.86, alpha=al)
    if ylim1:
        axs[0].set_ylim(*ylim1)
    axs[1].axhline(100, color='#ff6b6b', lw=0.9, ls='--')
    axs[1].axhline(80, color='#ffffff', lw=0.6, ls=':')
    axs[1].set_ylim(0, 110)
    for te, col in entry_marks:
        for a in axs:
            a.axvline(te, color=col, lw=0.8, ls='--', alpha=0.9)
    axs[0].set_ylabel(ylab1, color='#dde3ea', fontsize=7.5 * W / 1280 + 0.5)
    axs[1].set_ylabel(ylab2, color='#dde3ea', fontsize=7.5 * W / 1280 + 0.5)
    axs[1].set_xlabel('time [s]', color='#dde3ea', fontsize=7.5 * W / 1280 + 0.5)
    axs[1].set_xlim(0, t_end)
    if len(series) > 1:
        axs[0].legend(fontsize=6.5 * W / 1280 + 0.5, facecolor=(0.05, 0.07, 0.1), edgecolor='#556', labelcolor='#eef',
                      loc='upper right', ncol=1)
    fig.tight_layout(pad=0.4)
    fig.canvas.draw()
    img = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).copy()
    hpx = img.size[1]
    trans = [a.transData for a in axs]
    plt.close(fig)

    def mapper(i, t, y):
        x, yy = trans[i].transform((t, y))
        return x, hpx - yy
    return img, mapper


def draw_plot_cursor(hud, plot, mapper, xy, t, points):
    hud.paste(plot, xy)
    x0, _ = mapper(0, t, 1.0)
    y_top, _ = mapper(0, t, 1e3)[1], 0
    for i in (0, 1):
        ya = mapper(i, t, 1e-4 if i == 0 else 0)[1]
        yb = mapper(i, t, 1e3 if i == 0 else 110)[1]
        hud.d.line([xy[0] + x0, xy[1] + min(ya, yb), xy[0] + x0, xy[1] + max(ya, yb)], fill=(255, 255, 255, 140), width=1)
    for i, y, col in points:
        px, py = mapper(i, t, max(y, 1e-4) if i == 0 else y)
        rr = 3.5 * W / 1280
        hud.d.ellipse([xy[0] + px - rr, xy[1] + py - rr, xy[0] + px + rr, xy[1] + py + rr], fill=col)


# ------------------------------------------------------------------ frame timing and log access
def frame_times(t_end):
    if os.environ.get('PREVIEW'):
        return [0.0, 0.3 * t_end, t_end]
    n = int(PLAY_S * FPS)
    ts = list(np.linspace(0, t_end, n))
    return ts + [t_end] * int(HOLD_S * FPS)


def at(log, t):
    """last logged sample with time <= t (logs are dense: 1e-3 of the dilated time unit)."""
    tt = np.array([r['t'] for r in log]) if not hasattr(log, '_tt') else log._tt
    k = int(np.searchsorted(tt, t, side='right') - 1)
    return log[max(0, min(k, len(log) - 1))]


class Log(list):
    def __init__(self, data):
        for r in data:      # exact angle from ||I - R||_F = 2 sqrt(2) sin(theta / 2) (arccos loses precision near 0)
            if 'att_deg' in r:
                r['att_deg'] = np.degrees(2 * np.arcsin(min(1.0, r['e_R'] / (2 * np.sqrt(2)))))
        super().__init__(data)
        self._tt = np.array([r['t'] for r in data])


def write_media(frames_dir, name, n, gif_too=True):
    if os.environ.get('PREVIEW'):
        for i in range(n):
            shutil.copy(os.path.join(frames_dir, 'f_%04d.png' % i), os.path.join(OUTD, f'preview_{name}_{i}.png'))
        print('preview frames written'); return
    gif = os.path.join(OUTD, name + '.gif'); mp4 = os.path.join(OUTD, name + '.mp4')
    pat = os.path.join(frames_dir, 'f_%04d.png')
    gw = 960 if not FAST else 640
    if gif_too:
        subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(FPS), '-i', pat, '-vf',
                        f'scale={gw}:-1:flags=lanczos,split[s0][s1];[s0]palettegen=max_colors=256:stats_mode=diff[p];'
                        f'[s1][p]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle', gif], check=True)
    subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(FPS), '-i', pat, '-c:v', 'libx264',
                    '-pix_fmt', 'yuv420p', '-crf', '18', mp4], check=True)
    poster = os.path.join(OUTD, name + '_final.png')
    shutil.copy(os.path.join(frames_dir, 'f_%04d.png' % (n - 1)), poster)
    print('wrote', os.path.relpath(mp4 if not gif_too else gif, SIM))


def footer(hud, s_txt):
    y = H - 24 * W / 1280
    hud.box([0, y - 6 * W / 1280, W, H], fill=(5, 8, 14, 190), r=0)
    hud.text((12 * W / 1280, y - 1 * W / 1280), s_txt, 13, col=(190, 200, 215, 255))


def title_block(hud, l1, l2, l3=None):
    lines = [l for l in (l1, l2, l3) if l]
    hh = (30 + 22 * (len(lines) - 1)) * W / 1280
    hud.box([10 * W / 1280, 10 * W / 1280, 900 * W / 1280, 16 * W / 1280 + hh])
    hud.text((22 * W / 1280, 18 * W / 1280), l1, 21, bold=True)
    for i, l in enumerate(lines[1:]):
        hud.text((22 * W / 1280, (46 + 22 * i) * W / 1280), l, 15.5, col=(200, 210, 225, 255))


def time_block(hud, t, t_end, speed):
    x0 = W - 300 * W / 1280
    hud.box([x0, 10 * W / 1280, W - 10 * W / 1280, 70 * W / 1280])
    hud.text((x0 + 14 * W / 1280, 18 * W / 1280), f't = {t:7.1f} s', 21, mono=True, bold=True)
    hud.text((x0 + 14 * W / 1280, 46 * W / 1280), f'playback  x{speed:.1f} real time', 13.5, col=(190, 200, 215, 255))
    bx0, bx1 = x0 + 200 * W / 1280, W - 22 * W / 1280
    hud.d.rectangle([bx0, 26 * W / 1280, bx1, 34 * W / 1280], outline=(200, 200, 210, 200))
    hud.d.rectangle([bx0, 26 * W / 1280, bx0 + (bx1 - bx0) * min(1, t / t_end), 34 * W / 1280], fill=(120, 190, 255, 230))


# ------------------------------------------------------------------ scenes
def space_scene(names, positions, fov=40.0, w=W, h=H):
    sun = light('directional', 5.0, (1, 0.97, 0.92), direction=[-0.35, -0.85, -0.40])
    shine = light('directional', 0.6, (0.55, 0.7, 1.0), direction=[0.0, 0.45, 0.89])
    S = Scene(width=w, height=h, fov_y_deg=fov, env_map=ASSETS + '/textures/space_leo_equirect.png',
              lights=[sun, shine], shadows=True, near=0.02, far=60)
    for n, p in zip(names, positions):
        b = S.add_body(n)
        S.add_visual(b, gltf(A + 'cubesat_3u_deployed/cubesat_3u_deployed.gltf'), n + '_vis')
        add_triad(S, b, 0.30, 0.0045, 1.0, n + '_body')
        g = S.add_body(n + '_goal')
        add_triad(S, g, 0.30, 0.0032, 0.40, n + '_goal')
    return S


def iss_scene(names, skins, fov=46.0, w=None, h=None):
    Cc = np.array([15.0, -2.33, 5.2])
    lights = [light('point', 2.6, (1, 0.97, 0.92), position=list(Cc + [-2.0, 0.4, 1.0]), atten=[1, 0, 0.05]),
              light('point', 2.2, (0.95, 0.97, 1.0), position=list(Cc + [2.0, -0.4, 1.0]), atten=[1, 0, 0.05]),
              light('point', 1.0, (1, 1, 1), position=list(Cc + [0.0, 0.8, -0.4]), atten=[1, 0, 0.1])]
    S = Scene(width=w or W, height=h or H, fov_y_deg=fov, lights=lights, shadows=True, near=0.02, far=40)
    S.add_visual(None, gltf(A + 'iss_jpm/iss_jpm.gltf'), 'jpm')
    for n, sk in zip(names, skins):
        b = S.add_body(n)
        S.add_visual(b, gltf(A + f'astrobee_{sk}/astrobee_{sk}.gltf'), n + '_vis')
        add_triad(S, b, 0.42, 0.006, 1.0, n + '_body')
        g = S.add_body(n + '_goal')
        add_triad(S, g, 0.42, 0.0045, 0.40, n + '_goal')
    return S


def readout(hud, x, y, w, title, col, rows, bars, status):
    hh = (34 + 21 * len(rows) + 24 * len(bars) + (24 if status else 0)) * W / 1280
    hud.box([x, y, x + w, y + hh])
    hud.d.rectangle([x, y, x + 6 * W / 1280, y + hh], fill=col)
    hud.text((x + 16 * W / 1280, y + 8 * W / 1280), title, 16.5, bold=True)
    yy = y + 34 * W / 1280
    for k, v in rows:
        hud.text((x + 16 * W / 1280, yy), k, 14, col=(185, 195, 210, 255))
        hud.text((x + w - 14 * W / 1280, yy), v, 14.5, mono=True, anchor='ra')
        yy += 21 * W / 1280
    for frac, lab in bars:
        hud.bar(x + 16 * W / 1280, yy + 4 * W / 1280, 120 * W / 1280, 10 * W / 1280, frac, col, lab)
        yy += 24 * W / 1280
    if status:
        ok = status.startswith('entered')
        hud.text((x + 16 * W / 1280, yy + 2 * W / 1280), status, 14.5, bold=True,
                 col=(120, 235, 140, 255) if ok else (255, 214, 120, 255))
    return hh


def hex2rgba(h, a=255):
    return tuple(int(h[i:i + 2], 16) for i in (1, 3, 5)) + (a,)


# ------------------------------------------------------------------ E1
def render_E1():
    d = pickle.load(open(os.path.join(EXP, 'E1_cubesat_chart_ft.pkl'), 'rb'))
    keys = ['gamma=1.0', 'gamma=0.5']
    labels = ['Cayley chart  (γ = 1)', 'compressed radial chart  (γ = 0.5)']
    logs = [Log(d['runs'][k]['log']) for k in keys]
    Te = [d['runs'][k]['T_entry'] for k in keys]
    t_end = max(Te) * 1.04
    pos = [np.array([0.34, 0, 0]), np.array([-0.34, 0, 0])]     # camera looks along -y: image left = world +x
    names = ['g1', 'g05']
    S = space_scene(names, pos, fov=40)
    eye, tgt = np.array([0.06, 1.62, 0.40]), np.array([-0.16, 0.0, -0.10])
    X_WC = look_at(eye, tgt)
    S.finalize(X_WC)
    for n, p in zip(names, pos):
        S.pose(n + '_goal', np.eye(3), p)
    s = d['s']; lim = 1e-3; hmax = 1e-2
    series = []
    for i, lg in enumerate(logs):
        tt = lg._tt
        series.append(dict(t=tt, y1=np.array([r['att_deg'] for r in lg]),
                           y2=100 * np.array([max(r['wheel_tau'] / lim, r['wheel_h'] / hmax) for r in lg]),
                           label=['γ = 1', 'γ = 0.5'][i], color=COLORS[i]))
    plot, mapper = make_plot(series, t_end, 'attitude error [deg]', 'wheel use [% limit]',
                             entry_marks=[(Te[i], COLORS[i]) for i in range(2)], ylim1=(1e-4, 300))
    fd = tempfile.mkdtemp()
    ts = frame_times(t_end)
    speed = t_end / PLAY_S
    for k, t in enumerate(ts):
        recs = [at(lg, t) for lg in logs]
        for n, p, r in zip(names, pos, recs):
            S.pose(n, r['states'][0]['R'], p)
        img = S.render(X_WC)
        hud = HUD(img)
        title_block(hud, '3U CubeSat, deployed solar wings  ·  Drake physics  ·  3 reaction wheels',
                    'Same finite-time law, two full-image charts (Cayley γ = 1, radial γ = 0.5), 165° rest-to-rest slew',
                    'solid axes: body frame   ·   faint axes: goal attitude (R = I)')
        time_block(hud, t, t_end, speed)
        for i, (n, p) in enumerate(zip(names, pos)):
            if t >= max(Te):                                # the result banner takes this place at the end
                break
            u, v = project(X_WC, p + [0, 0, 0.27], 40)
            hud.box([u - 150 * W / 1280, v - 30 * W / 1280, u + 150 * W / 1280, v - 4 * W / 1280], fill=(8, 12, 20, 150))
            hud.text((u, v - 17 * W / 1280), labels[i], 15.5, bold=True, col=hex2rgba(COLORS[i]), anchor='mm')
        for i, r in enumerate(recs):
            done = t >= Te[i]
            st = f'entered 1e-6 ball at {Te[i]:.1f} s' if done else 'slewing ...'
            readout(hud, 12 * W / 1280 + i * 300 * W / 1280, H - 228 * W / 1280, 290 * W / 1280, labels[i].split('  ')[0] + ['  (γ = 1)', '  (γ = 0.5)'][i],
                    hex2rgba(COLORS[i]),
                    [('attitude error', f"{r['att_deg']:8.3f}°"),
                     ('body rate', f"{np.degrees(r['rate']):7.3f}°/s"),
                     ('wheel speed (max)', f"{r['wheel_rpm']:6.0f} rpm")],
                    [(r['wheel_tau'] / lim / 1.0, f"τ {1e3 * r['wheel_tau']:.2f}/1 mN·m"),
                     (r['wheel_h'] / hmax, f"h {1e3 * r['wheel_h']:.2f}/10 mN·m·s")], st)
        draw_plot_cursor(hud, plot, mapper, (W - plot.size[0] - 12 * W / 1280, H - plot.size[1] - 34 * W / 1280), t,
                         [(0, recs[i]['att_deg'], hex2rgba(COLORS[i])) for i in range(2)])
        if t >= max(Te):
            msg = (f"settling-time ratio  T(γ=0.5) / T(γ=1):  measured {d['ratio_measured']:.4f}   "
                   f"·   closed-form prediction: {d['ratio_predicted_eq33']:.4f}")
            hud.box([W / 2 - 430 * W / 1280, 100 * W / 1280, W / 2 + 430 * W / 1280, 136 * W / 1280], fill=(10, 40, 20, 200))
            hud.text((W / 2, 118 * W / 1280), msg, 16, bold=True, col=(150, 255, 170, 255), anchor='mm')
        footer(hud, f'Controller: the paper’s law, ported line by line from its MATLAB code (checked to 1e-15). '
                    f'Exact time rescaling s = {s:.4f} keeps the wheels within 80% of their limits. No saturation, no switching.')
        Image.fromarray(hud.done()).save(os.path.join(fd, 'f_%04d.png' % k))
        if k % 40 == 0:
            print('E1 frame', k, '/', len(ts))
    write_media(fd, 'E1_cubesat_chart_comparison', len(ts))


# ------------------------------------------------------------------ E2 (2 x 2 tiles)
def render_E2():
    d = pickle.load(open(os.path.join(EXP, 'E2_astrobee_benchmark.pkl'), 'rb'))
    import platforms as PF
    laws = ['FxT:1', 'FxT:0.5', 'Zou', 'Guan']
    names = {'FxT:1': 'Proposed FxT, Cayley chart (γ = 1)', 'FxT:0.5': 'Proposed FxT, radial chart (γ = 0.5)',
             'Zou': 'Zou et al. (Automatica 2020), Eq. (29)', 'Guan': 'Guan et al. (IEEE TAC 2025), Eq. (31)'}
    logs = {l: Log(d['runs'][l]['log']) for l in laws}
    Te = {l: d['runs'][l]['T_entry'] for l in laws}
    t_end = max(Te.values()) * 1.04
    s = d['s']; wl, al = PF.ASTROBEE_OMEGA_MAX, PF.ASTROBEE_ALPHA_MAX
    tw, th = W // 2, H // 2
    Cc = PF.ISS_JPM_CENTER
    S = iss_scene(['bee'], ['bumble'], fov=46, w=tw, h=th)
    X_WC = look_at(Cc + [-1.55, 0.95, 0.50], Cc + [0.0, 0.0, 0.27])
    S.finalize(X_WC)
    series = [dict(t=logs[l]._tt, y1=np.array([r['att_deg'] for r in logs[l]]),
                   y2=100 * np.array([max(r['rate'] / wl, r['alpha'] / al) for r in logs[l]]),
                   label=l.replace('FxT:', 'FxT γ='), color=COLORS[i]) for i, l in enumerate(laws)]
    plot, mapper = make_plot(series, t_end, 'tracking error [deg]', 'envelope use [%]',
                             entry_marks=[(Te[l], COLORS[i]) for i, l in enumerate(laws)], size=(400, 300), ylim1=(1e-3, 300))
    fd = tempfile.mkdtemp()
    ts = frame_times(t_end)
    speed = t_end / PLAY_S
    for k, t in enumerate(ts):
        canvas = np.zeros((H, W, 3), np.uint8)
        Rd = C.benchmark_reference(t, s)[0]
        recs = {}
        for i, l in enumerate(laws):
            r = at(logs[l], t); recs[l] = r
            S.pose('bee', r['states'][0]['R'], Cc); S.pose('bee_goal', Rd, Cc)
            canvas[(i // 2) * th:(i // 2 + 1) * th, (i % 2) * tw:(i % 2 + 1) * tw] = S.render(X_WC)
        hud = HUD(canvas)
        for i, l in enumerate(laws):
            x0, y0 = (i % 2) * tw, (i // 2) * th
            hud.d.rectangle([x0, y0, x0 + tw - 1, y0 + th - 1], outline=(30, 40, 55, 255), width=2)
            r = recs[l]
            done = t >= Te[l]
            yb = y0 + (8 if i >= 2 else 84) * W / 1280
            bw, bh = 392 * W / 1280, 112 * W / 1280
            xb = x0 + 8 * W / 1280 if i % 2 == 0 else x0 + tw - 8 * W / 1280 - bw
            hud.box([xb, yb, xb + bw, yb + bh])
            hud.d.rectangle([xb, yb, xb + 6 * W / 1280, yb + bh], fill=hex2rgba(COLORS[i]))
            xt = xb + 16 * W / 1280
            hud.text((xt, yb + 6 * W / 1280), names[l], 15, bold=True, col=hex2rgba(COLORS[i]))
            hud.text((xt, yb + 30 * W / 1280), f"tracking error {r['att_deg']:8.3f}°", 13.5, mono=True)
            hud.text((xt, yb + 50 * W / 1280), f"|ω| {r['rate']:.4f} rad/s   |α| {r['alpha']:.4f} rad/s²", 13.5, mono=True)
            pk = d['runs'][l]['peaks']
            hud.text((xt, yb + 71 * W / 1280),
                     f"matched gain c = {d['runs'][l]['c_matched']:.3f}   peak envelope use {100 * max(pk['rate'] / wl, pk['alpha'] / al):.0f}%",
                     13, col=(190, 200, 215, 255))
            hud.text((xt, yb + 91 * W / 1280),
                     f'entered 1e-3 ball at {Te[l]:.1f} s' if done else 'tracking ...', 13.5, bold=True,
                     col=(120, 235, 140, 255) if done else (255, 214, 120, 255))
        title_block(hud, 'NASA Astrobee in the ISS Kibo module  ·  Drake physics  ·  four laws, same robot',
                    'The paper’s benchmark: same reference, same 117° initial error, gains rescaled so all four settle together',
                    None)
        time_block(hud, t, t_end, speed)
        draw_plot_cursor(hud, plot, mapper, (W / 2 - plot.size[0] / 2, H / 2 - plot.size[1] / 2 + 10 * W / 1280), t,
                         [(0, recs[l]['att_deg'], hex2rgba(COLORS[i])) for i, l in enumerate(laws)])
        footer(hud, f'solid axes: body  ·  faint axes: moving reference R_d(t). Laws as in the paper’s MATLAB benchmark '
                    f'(checked to 1e-14). Exact time rescaling s = {s:.4f} fits the ISS flight envelope.')
        Image.fromarray(hud.done()).save(os.path.join(fd, 'f_%04d.png' % k))
        if k % 40 == 0:
            print('E2 frame', k, '/', len(ts))
    write_media(fd, 'E2_astrobee_benchmark_4laws', len(ts))


# ------------------------------------------------------------------ E2, one law per video (for side-by-side viewing)
E2_TAGS = {'FxT:1': 'proposed_gamma1', 'FxT:0.5': 'proposed_gamma0p5', 'Zou': 'zou', 'Guan': 'guan'}


def render_E2_single(law):
    d = pickle.load(open(os.path.join(EXP, 'E2_astrobee_benchmark.pkl'), 'rb'))
    import platforms as PF
    laws = ['FxT:1', 'FxT:0.5', 'Zou', 'Guan']
    names = {'FxT:1': 'Proposed: fixed-time law, Cayley chart (γ = 1)', 'FxT:0.5': 'Proposed: fixed-time law, radial chart (γ = 0.5)',
             'Zou': 'Baseline: Zou et al., Automatica 2020', 'Guan': 'Baseline: Guan et al., IEEE TAC 2025'}
    logs = {l: Log(d['runs'][l]['log']) for l in laws}
    Te = {l: d['runs'][l]['T_entry'] for l in laws}
    t_end = max(Te.values()) * 1.04
    s = d['s']; wl, al = PF.ASTROBEE_OMEGA_MAX, PF.ASTROBEE_ALPHA_MAX
    Cc = PF.ISS_JPM_CENTER
    S = iss_scene(['bee'], ['bumble'], fov=44)
    X_WC = look_at(Cc + [-1.25, 0.78, 0.36], Cc + [0.0, 0.0, 0.05])
    S.finalize(X_WC)
    i0 = laws.index(law)
    series = [dict(t=logs[l]._tt, y1=np.array([r['att_deg'] for r in logs[l]]),
                   y2=100 * np.array([max(r['rate'] / wl, r['alpha'] / al) for r in logs[l]]),
                   label=l.replace('FxT:', 'FxT γ='), color=COLORS[i], lw=2.2 if l == law else 0.9,
                   alpha=1.0 if l == law else 0.35) for i, l in enumerate(laws)]
    plot, mapper = make_plot(series, t_end, 'tracking error [deg]', 'envelope use [%]',
                             entry_marks=[(Te[law], COLORS[i0])], ylim1=(1e-3, 300))
    lg = logs[law]; pk = d['runs'][law]['peaks']; col = hex2rgba(COLORS[i0])
    fd = tempfile.mkdtemp(); ts = frame_times(t_end); speed = t_end / PLAY_S
    for k, t in enumerate(ts):
        r = at(lg, t)
        S.pose('bee', r['states'][0]['R'], Cc); S.pose('bee_goal', C.benchmark_reference(t, s)[0], Cc)
        hud = HUD(S.render(X_WC))
        title_block(hud, names[law], 'Same Astrobee, same moving reference, same 117° initial error as the other three laws',
                    'solid axes: Astrobee body frame   ·   faint axes: moving reference R_d(t)')
        time_block(hud, t, t_end, speed)
        done = t >= Te[law]
        readout(hud, 12 * W / 1280, H - 232 * W / 1280, 360 * W / 1280, law.replace('FxT:', 'FxT γ = '), col,
                [('tracking error', f"{r['att_deg']:8.3f}°"), ('matched gain c', f"{d['runs'][law]['c_matched']:.3f}"),
                 ('peak envelope use', f"{100 * max(pk['rate'] / wl, pk['alpha'] / al):.0f} %")],
                [(r['rate'] / wl, f"|ω| {r['rate']:.3f} / {wl} rad/s"), (r['alpha'] / al, f"|α| {r['alpha']:.3f} / {al} rad/s²")],
                f'entered 1e-3 ball at {Te[law]:.1f} s' if done else 'tracking ...')
        draw_plot_cursor(hud, plot, mapper, (W - plot.size[0] - 12 * W / 1280, H - plot.size[1] - 34 * W / 1280), t,
                         [(0, r['att_deg'], col)])
        footer(hud, f'Drake physics. All four laws share one exact time rescaling s = {s:.4f}, set by the largest '
                    f'demand of the four, so the ISS flight envelope holds for every law.')
        Image.fromarray(hud.done()).save(os.path.join(fd, 'f_%04d.png' % k))
    write_media(fd, 'E2_single_' + E2_TAGS[law], len(ts), gif_too=False)
    print('E2 single', law, 'done')


# ------------------------------------------------------------------ E3
def render_E3():
    d = pickle.load(open(os.path.join(EXP, 'E3_astrobee_tracking.pkl'), 'rb'))
    r0 = d['runs']['FxT:1']; lg = Log(r0['log']); Te = r0['T_entry']; s = d['s']
    t_end = Te * 1.06
    import platforms as PF
    Cc = PF.ISS_JPM_CENTER
    S = iss_scene(['bee'], ['bumble'], fov=46)
    X_WC = look_at(Cc + [-1.15, 0.72, 0.30], Cc + [0.05, 0, -0.02])
    S.finalize(X_WC)
    wl, al = PF.ASTROBEE_OMEGA_MAX, PF.ASTROBEE_ALPHA_MAX
    series = [dict(t=lg._tt, y1=np.array([r['att_deg'] for r in lg]),
                   y2=100 * np.array([max(r['rate'] / wl, r['alpha'] / al) for r in lg]), label='FxT γ = 1',
                   color=COLORS[0])]
    plot, mapper = make_plot(series, t_end, 'tracking error [deg]', 'envelope use [%]', entry_marks=[(Te, COLORS[0])],
                             ylim1=(1e-3, 300))
    fd = tempfile.mkdtemp(); ts = frame_times(t_end); speed = t_end / PLAY_S
    for k, t in enumerate(ts):
        r = at(lg, t)
        S.pose('bee', r['states'][0]['R'], Cc); S.pose('bee_goal', C.benchmark_reference(t, s)[0], Cc)
        hud = HUD(S.render(X_WC))
        title_block(hud, 'NASA Astrobee (Bumble) in the ISS Kibo module  ·  Drake physics',
                    'Proposed fixed-time law, Cayley chart, tracking the paper’s moving reference R_d(t)',
                    'solid axes: Astrobee body frame   ·   faint axes: moving reference R_d(t)')
        time_block(hud, t, t_end, speed)
        done = t >= Te
        readout(hud, 12 * W / 1280, H - 232 * W / 1280, 330 * W / 1280, 'Astrobee "Bumble"', hex2rgba(COLORS[0]),
                [('tracking error', f"{r['att_deg']:8.3f}°"), ('rate error', f"{np.degrees(r['e_W']):7.3f}°/s"),
                 ('body torque', f"{1e3 * r['tau_norm']:6.2f} mN·m")],
                [(r['rate'] / wl, f"|ω| {r['rate']:.3f} / {wl} rad/s"), (r['alpha'] / al, f"|α| {r['alpha']:.3f} / {al} rad/s²")],
                f'entered 1e-4 ball at {Te:.1f} s' if done else 'tracking ...')
        draw_plot_cursor(hud, plot, mapper, (W - plot.size[0] - 12 * W / 1280, H - plot.size[1] - 34 * W / 1280), t,
                         [(0, r['att_deg'], hex2rgba(COLORS[0]))])
        footer(hud, f'Mass/inertia: NASA Astrobee URDF. Envelope: ISS "nominal" flight mode (iss.config). Controller unchanged; '
                    f'exact time rescaling s = {s:.4f}.')
        Image.fromarray(hud.done()).save(os.path.join(fd, 'f_%04d.png' % k))
        if k % 40 == 0:
            print('E3 frame', k, '/', len(ts))
    write_media(fd, 'E3_astrobee_so3_tracking', len(ts))


# ------------------------------------------------------------------ project-page hero: E4 without any overlay
def render_hero():
    d = pickle.load(open(os.path.join(EXP, 'E4_astrobee_pair_so4.pkl'), 'rb'))
    r0 = d['runs']['beta=0.0']; lg = Log(r0['log']); t_end = r0['T_entry'] * 1.06
    import platforms as PF
    Cc = PF.ISS_JPM_CENTER
    P = [Cc + [0, 0.40, 0], Cc + [0, -0.40, 0]]
    S = iss_scene(['b1', 'b2'], ['bumble', 'honey'], fov=50)
    X_WC = look_at(Cc + [-1.55, 0.0, 0.30], Cc + [0, 0, -0.02])
    S.finalize(X_WC)
    S.pose('b1_goal', np.eye(3), P[0]); S.pose('b2_goal', np.eye(3), P[1])
    fd = tempfile.mkdtemp(); ts = frame_times(t_end)
    for k, t in enumerate(ts):
        r = at(lg, t)
        S.pose('b1', r['states'][0]['R'], P[0]); S.pose('b2', r['states'][1]['R'], P[1])
        Image.fromarray(S.render(X_WC)).save(os.path.join(fd, 'f_%04d.png' % k))
    write_media(fd, 'hero_so4_pair', len(ts), gif_too=False)


# ------------------------------------------------------------------ E4
def render_E4(beta_key):
    d = pickle.load(open(os.path.join(EXP, 'E4_astrobee_pair_so4.pkl'), 'rb'))
    r0 = d['runs'][beta_key]; lg = Log(r0['log']); Te = r0['T_entry']; s = d['s']
    beta = r0['beta']
    t_end = Te * 1.06
    import platforms as PF
    Cc = PF.ISS_JPM_CENTER
    P = [Cc + [0, 0.40, 0], Cc + [0, -0.40, 0]]
    S = iss_scene(['b1', 'b2'], ['bumble', 'honey'], fov=50)
    X_WC = look_at(Cc + [-1.75, 0.0, 0.38], Cc + [0, 0, -0.06])
    S.finalize(X_WC)
    S.pose('b1_goal', np.eye(3), P[0]); S.pose('b2_goal', np.eye(3), P[1])
    wl, al = PF.ASTROBEE_OMEGA_MAX, PF.ASTROBEE_ALPHA_MAX
    series = [dict(t=lg._tt, y1=np.array([r[n + '_att_deg'] for r in lg]),
                   y2=100 * np.array([max(r[n + '_rate'] / wl, r[n + '_alpha'] / al) for r in lg]),
                   label=lab, color=COLORS[i]) for i, (n, lab) in enumerate((('bumble', 'Bumble'), ('honey', 'Honey')))]
    plot, mapper = make_plot(series, t_end, 'attitude error [deg]', 'envelope use [%]', entry_marks=[(Te, '#ffffff')],
                             ylim1=(1e-3, 300))
    fd = tempfile.mkdtemp(); ts = frame_times(t_end); speed = t_end / PLAY_S
    tag = 'b0' if beta == 0 else 'b004'
    for k, t in enumerate(ts):
        r = at(lg, t)
        S.pose('b1', r['states'][0]['R'], P[0]); S.pose('b2', r['states'][1]['R'], P[1])
        hud = HUD(S.render(X_WC))
        title_block(hud, 'Two NASA Astrobees (Bumble + Honey) as one SO(4) system  ·  Drake physics',
                    f'Proposed fixed-time law on SO(4), polynomial chart β = {beta:g}, the paper’s SO(4) initial state',
                    'R(p, q): x -> p x conj(q) lies in SO(4) for the attitude quaternions p, q; one coupled controller drives both')
        time_block(hud, t, t_end, speed)
        for i, (nm, p) in enumerate((('Bumble', P[0]), ('Honey', P[1]))):
            u, v = project(X_WC, p + [0, 0, 0.36], 50)
            hud.box([u - 70 * W / 1280, v - 30 * W / 1280, u + 70 * W / 1280, v - 4 * W / 1280], fill=(8, 12, 20, 150))
            hud.text((u, v - 17 * W / 1280), nm, 16, bold=True, col=hex2rgba(COLORS[i]), anchor='mm')
        done = t >= Te
        for i, n in enumerate(('bumble', 'honey')):
            readout(hud, 12 * W / 1280 + i * 318 * W / 1280, H - 205 * W / 1280, 308 * W / 1280, n.capitalize(), hex2rgba(COLORS[i]),
                    [('attitude error', f"{r[n + '_att_deg']:8.3f}°"), ('body rate', f"{np.degrees(r[n + '_rate']):7.3f}°/s")],
                    [(r[n + '_rate'] / wl, f"ω {r[n + '_rate']:.3f}/{wl} rad/s"), (r[n + '_alpha'] / al, f"α {r[n + '_alpha']:.3f}/{al} rad/s²")], None)
        xs = 12 * W / 1280; ys = H - 292 * W / 1280
        hud.box([xs, ys, xs + 626 * W / 1280, ys + 80 * W / 1280])
        hud.text((xs + 14 * W / 1280, ys + 8 * W / 1280), 'SO(4) state', 15, bold=True)
        hud.text((xs + 14 * W / 1280, ys + 32 * W / 1280),
                 f"|I - R|_F {r['e_R']:.2e}   |Ω| {r['e_W']:.2e}   plane angles {r['plane1_deg']:5.1f}°, {r['plane2_deg']:5.1f}°",
                 13.5, mono=True)
        hud.text((xs + 14 * W / 1280, ys + 54 * W / 1280),
                 f'both entered the 1e-4 ball together at {Te:.1f} s' if done else
                 f"chart margin σ_min(I+R) = {r['sigma_IplusR']:.3f} > 0  (away from det(I+R) = 0)", 13.5, bold=done,
                 col=(120, 235, 140, 255) if done else (200, 210, 225, 255))
        draw_plot_cursor(hud, plot, mapper, (W - plot.size[0] - 12 * W / 1280, H - plot.size[1] - 34 * W / 1280), t,
                         [(0, r['bumble_att_deg'], hex2rgba(COLORS[0])), (0, r['honey_att_deg'], hex2rgba(COLORS[1]))])
        footer(hud, f'solid axes: body  ·  faint axes: goal (R = I). Torques from the SO(4) law via (dw1, dw2) = M^-1 u and Euler’s '
                    f'equation. Matches the MATLAB SO(4) traces (gate G5). Exact time rescaling s = {s:.4f}.')
        Image.fromarray(hud.done()).save(os.path.join(fd, 'f_%04d.png' % k))
        if k % 40 == 0:
            print('E4', tag, 'frame', k, '/', len(ts))
    write_media(fd, f'E4_astrobee_pair_so4_beta{"0" if beta == 0 else "0p04"}', len(ts))


if __name__ == '__main__':
    todo = [a for a in sys.argv[1:] if not a.startswith('--')] or ['E1', 'E2', 'E2s', 'E3', 'E4b0', 'E4b4', 'hero']
    for e in todo:
        {'E1': render_E1, 'E2': render_E2, 'E2s': lambda: [render_E2_single(l) for l in E2_TAGS], 'E3': render_E3, 'hero': render_hero,
         'E4b0': lambda: render_E4('beta=0.0'), 'E4b4': lambda: render_E4('beta=0.04')}[e]()
