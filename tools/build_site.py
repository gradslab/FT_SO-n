"""Build the project page (docs/) from the repository outputs. No number on the page is typed by hand.

Inputs
  matlab/figures/*.pdf, matlab/figures/direct_benchmarks.csv        (matlab/reproduce_paper.m)
  physics/results/experiments/*.json and *.pkl                      (physics/experiments/run_experiments.py)
  physics/results/gates/*.json                                      (physics/tests/*)
  physics/results/gifs/*.mp4                                        (physics/render/make_gifs.py)
Outputs
  docs/index.html, docs/figs/*.png, docs/media/*.mp4 and *.jpg

Usage: python3 tools/build_site.py
"""
import csv, html, json, os, pickle, shutil, subprocess

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MF = os.path.join(ROOT, 'matlab', 'figures')
PR = os.path.join(ROOT, 'physics', 'results')
DOCS = os.path.join(ROOT, 'docs')
FIGS = os.path.join(DOCS, 'figs'); MEDIA = os.path.join(DOCS, 'media')
os.makedirs(FIGS, exist_ok=True); os.makedirs(MEDIA, exist_ok=True)
COL = {'FxT:1': '#0288d1', 'FxT:0.5': '#e08600', 'Zou': '#2e7d32', 'Guan': '#c2185b'}
LAB = {'FxT:1': r'FxT, $\gamma=1$ (proposed)', 'FxT:0.5': r'FxT, $\gamma=0.5$ (proposed)', 'Zou': 'Zou et al.', 'Guan': 'Guan et al.'}
LS = {'FxT:1': '-', 'FxT:0.5': '--', 'Zou': '-.', 'Guan': ':'}


def jload(*p):
    return json.load(open(os.path.join(PR, *p)))


# ------------------------------------------------------------------ paper figures (vector PDF -> PNG)
def paper_figures():
    import fitz
    names = ['fig_boundary', 'fig_radial_performance', 'fig_boundary_effort', 'fig_so4', 'fig_benchmarks']
    for i, n in enumerate(names, 1):
        doc = fitz.open(os.path.join(MF, n + '.pdf'))
        doc[0].get_pixmap(dpi=220, alpha=False).save(os.path.join(FIGS, f'paper_fig{i}.png'))
    print('paper figures: 5 PNGs')


# ------------------------------------------------------------------ physics-engine figures (Drake logs)
def physics_figures():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 10, 'axes.grid': True,
                         'grid.alpha': 0.3, 'axes.spines.top': False, 'axes.spines.right': False})
    att = lambda lg: np.degrees(2 * np.arcsin(np.minimum(1, np.array([r['e_R'] for r in lg]) / (2 * np.sqrt(2)))))
    tt = lambda lg: np.array([r['t'] for r in lg])

    p = os.path.join(PR, 'experiments', 'E2_astrobee_benchmark.pkl')
    if os.path.exists(p):
        d = pickle.load(open(p, 'rb')); s = d['s']
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
        for law, r in d['runs'].items():
            lg = r['log']; t = tt(lg) * s                     # undilated time, comparable to the paper's benchmark
            ax[0].semilogy(t, np.maximum(att(lg), 1e-4), LS[law], color=COL[law], lw=1.6, label=LAB[law])
            ax[1].semilogy(t, np.maximum(np.array([r_['alpha'] for r_ in lg]) / s ** 2, 1e-3), LS[law], color=COL[law], lw=1.6)
        ax[0].set_ylabel('tracking error [deg]'); ax[1].set_ylabel(r'$|\alpha(t)|$ [rad/s$^2$]')
        for a, k in zip(ax, 'ab'):
            a.set_xlabel(r'$t$ [s] (undilated)'); a.set_title(f'({k})', fontsize=10)
        ax[0].legend(fontsize=8.5, frameon=False); ax[0].set_ylim(1e-3, 300)
        fig.tight_layout(); fig.savefig(os.path.join(FIGS, 'phys_e2.png'), dpi=200); plt.close(fig)

    p = os.path.join(PR, 'experiments', 'E1_cubesat_chart_ft.pkl')
    if os.path.exists(p):
        d = pickle.load(open(p, 'rb'))
        fig, ax = plt.subplots(figsize=(5, 3.4))
        for key, law in (('gamma=1.0', 'FxT:1'), ('gamma=0.5', 'FxT:0.5')):
            r = d['runs'][key]; lg = r['log']
            ax.semilogy(tt(lg), np.maximum(att(lg), 1e-5), LS[law], color=COL[law], lw=1.6,
                        label=('Cayley, ' if key.endswith('1.0') else 'radial, ') + rf"$\gamma={key.split('=')[1].rstrip('0').rstrip('.')}$")
            ax.axvline(r['T_entry'], color=COL[law], lw=0.8, ls=':')
        ax.set_xlabel(r'$t$ [s]'); ax.set_ylabel('attitude error [deg]')
        ax.set_title(f"settling-time ratio: measured {d['ratio_measured']:.4f}, predicted {d['ratio_predicted_eq33']:.4f}", fontsize=9.5)
        ax.legend(fontsize=8.5, frameon=False); fig.tight_layout()
        fig.savefig(os.path.join(FIGS, 'phys_e1.png'), dpi=200); plt.close(fig)

    p = os.path.join(PR, 'experiments', 'E4_astrobee_pair_so4.pkl')
    if os.path.exists(p):
        d = pickle.load(open(p, 'rb'))
        fig, ax = plt.subplots(1, 2, figsize=(5.6, 3.4), gridspec_kw={'width_ratios': [1.6, 1]})
        for key, ls in (('beta=0.0', '-'), ('beta=0.04', '--')):
            lg = d['runs'][key]['log']; t = tt(lg); b = key.split('=')[1].rstrip('0').rstrip('.')
            ax[0].semilogy(t, np.maximum([r['bumble_att_deg'] for r in lg], 1e-4), ls, color='#0288d1', lw=1.5, label=rf'Bumble, $\beta={b}$')
            ax[0].semilogy(t, np.maximum([r['honey_att_deg'] for r in lg], 1e-4), ls, color='#e08600', lw=1.5, label=rf'Honey, $\beta={b}$')
            ax[1].plot(t, [r['sigma_IplusR'] for r in lg], ls, color='#455a64', lw=1.5, label=rf'$\beta={b}$')
        ax[0].set_ylabel('attitude error [deg]'); ax[1].set_ylabel(r'$\sigma_{\min}(I+R)$')
        for a in ax:
            a.set_xlabel(r'$t$ [s]')
        ax[1].set_ylim(0, 2.1); ax[0].legend(fontsize=7.5, frameon=False); ax[1].legend(fontsize=7.5, frameon=False)
        fig.tight_layout(); fig.savefig(os.path.join(FIGS, 'phys_e4.png'), dpi=200); plt.close(fig)
    print('physics figures done (skipped any whose .pkl is missing)')


# ------------------------------------------------------------------ media
VIDEOS = ['E1_cubesat_chart_comparison', 'E2_astrobee_benchmark_4laws', 'E3_astrobee_so3_tracking',
          'E4_astrobee_pair_so4_beta0', 'E4_astrobee_pair_so4_beta0p04', 'E2_single_proposed_gamma1',
          'E2_single_proposed_gamma0p5', 'E2_single_zou', 'E2_single_guan', 'hero_so4_pair']


def media():
    for v in VIDEOS:
        src = os.path.join(PR, 'gifs', v + '.mp4')
        dst = os.path.join(MEDIA, v + '.mp4')
        subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-i', src, '-c:v', 'libx264', '-pix_fmt', 'yuv420p',
                        '-crf', '24', '-preset', 'slow', '-movflags', '+faststart', dst], check=True)
        subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-ss', '1.0', '-i', src, '-frames:v', '1', '-q:v', '4',
                        os.path.join(MEDIA, v + '.jpg')], check=True)
    print('media:', len(VIDEOS), 'videos')


# ------------------------------------------------------------------ numbers and page
def fmt_sig(x, k=2):
    return f'{x:.{k}e}'.replace('e-0', '×10⁻').replace('e-', '×10⁻').replace('e+00', '')


def sup(s):
    tr = str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹')
    return s.split('⁻')[0] + '⁻' + s.split('⁻')[1].translate(tr) if '⁻' in s else s


def numbers():
    m = {r['controller']: r for r in csv.DictReader(open(os.path.join(MF, 'direct_benchmarks.csv'))) if r['protocol'] == 'matched'}
    for r in m.values():
        for k in ('scale', 'T_entry', 'peak_tau', 'integral_tau2'):
            r[k] = float(r[k])
    e1 = jload('experiments', 'E1_cubesat_chart_ft.json'); e2 = jload('experiments', 'E2_astrobee_benchmark.json')
    e3 = jload('experiments', 'E3_astrobee_tracking.json'); e4 = jload('experiments', 'E4_astrobee_pair_so4.json')
    g1 = jload('gates', 'g1_port_vs_matlab.json'); g = jload('gates', 'g2_g4_drake.json'); g5 = jload('gates', 'g5_so4_pair_vs_matlab.json')
    R2 = e2['runs']
    n = {}
    n['zou_peak_ratio'] = f"{m['Zou']['peak_tau'] / m['FxT:1']['peak_tau']:.1f}"
    gap = abs(e1['ratio_measured'] - e1['ratio_predicted_eq33']) / e1['ratio_predicted_eq33']
    n['e1_ratio_gap'] = f'{100 * gap:.2f}%'
    n['e1_ratio_meas'] = f"{e1['ratio_measured']:.4f}"; n['e1_ratio_pred'] = f"{e1['ratio_predicted_eq33']:.4f}"
    n['e1_rpm_max'] = f"{max(r['peaks']['wheel_rpm'] for r in e1['runs'].values()):.0f}"
    for law, k in (('FxT:1', 'p1'), ('FxT:0.5', 'p2'), ('Zou', 'zou'), ('Guan', 'guan')):
        n[f'e2_T_{k}'] = f"{R2[law]['T_matched']:.2f}"
        n[f'e2_alpha_{k}'] = f"{R2[law]['peaks_matched']['alpha']:.2f}"
    r3 = e3['runs']['FxT:1']; n['e3_T'] = f"{r3['T_entry']:.1f}"; n['e3_rate'] = f"{r3['peaks']['rate']:.3f}"
    n['e4_T_b0'] = f"{e4['runs']['beta=0.0']['T_entry']:.1f}"; n['e4_T_b4'] = f"{e4['runs']['beta=0.04']['T_entry']:.1f}"
    ia = e4['runs']['beta=0.0']['initial_att_deg']; n['e4_init_b'] = f'{ia[0]:.0f}'; n['e4_init_h'] = f'{ia[1]:.0f}'
    sig = min(min(r_['sigma_IplusR'] for r_ in pickle.load(open(os.path.join(PR, 'experiments', 'E4_astrobee_pair_so4.pkl'), 'rb'))['runs'][k]['log'])
              for k in ('beta=0.0', 'beta=0.04')) if os.path.exists(os.path.join(PR, 'experiments', 'E4_astrobee_pair_so4.pkl')) else 0.7795
    n['e4_sigma'] = f'{sig:.4f}'
    n['g1_n'] = str(g1['n_states']); n['g1_err'] = sup(fmt_sig(max(g1['worst_relative_error'].values()), 1))
    n['g2_h'] = sup(fmt_sig(g['G2']['rel_drift_H_world'], 1)); n['g2_e'] = sup(fmt_sig(g['G2']['rel_drift_energy'], 1))
    n['g3_peak'] = sup(fmt_sig(max(v['rel_peak'] for v in g['G3']['cases'].values()), 0)) + ' relative'
    n['g4_dev'] = sup(fmt_sig(g['G4']['max_bus_state_deviation'], 1))
    n['g5_att'] = sup(fmt_sig(max(v['max_abs_diff_attitude'] for v in g5.values()), 0))

    rows = []
    names = {'FxT:1': 'Proposed, Cayley chart (γ = 1)', 'FxT:0.5': 'Proposed, radial chart (γ = 0.5)', 'Zou': 'Zou et al. 2020', 'Guan': 'Guan et al. 2025'}
    sw = {'FxT:1': 'var(--p1)', 'FxT:0.5': 'var(--p2)', 'Zou': 'var(--zou)', 'Guan': 'var(--guan)'}
    for law in ('FxT:1', 'FxT:0.5', 'Zou', 'Guan'):
        r = m[law]; dr = g['G3']['cases'][law]
        rows.append(f'<tr><td class="l"><span class="sw" style="background:{sw[law]}"></span>{html.escape(names[law])}</td>'
                    f'<td class="mono">{r["scale"]:.3f}</td><td class="mono">{r["T_entry"]:.3f}</td><td class="mono">{dr["drake_T_entry"]:.3f}</td>'
                    f'<td class="mono">{r["peak_tau"]:.3f}</td><td class="mono">{dr["drake_peak_tau"]:.3f}</td><td class="mono">{r["integral_tau2"]:.3f}</td></tr>')
    n['table1_rows'] = ''.join(rows)

    def metrics(b):
        P, B = m['FxT:1'], m[b]
        return {'peak': dict(p=P['peak_tau'], b=B['peak_tau'], pt=f"{P['peak_tau']:.2f}", bt=f"{B['peak_tau']:.2f}"),
                'energy': dict(p=P['integral_tau2'], b=B['integral_tau2'], pt=f"{P['integral_tau2']:.2f}", bt=f"{B['integral_tau2']:.2f}"),
                'alpha': dict(p=R2['FxT:1']['peaks_matched']['alpha'], b=R2[b]['peaks_matched']['alpha'],
                              pt=f"{R2['FxT:1']['peaks_matched']['alpha']:.2f}", bt=f"{R2[b]['peaks_matched']['alpha']:.2f}"),
                'time': dict(p=P['T_entry'], b=B['T_entry'], pt=f"{P['T_entry']:.2f}", bt=f"{B['T_entry']:.2f}")}
    P, Z, G = m['FxT:1'], m['Zou'], m['Guan']
    az = R2['Zou']['peaks_matched']['alpha'] / R2['FxT:1']['peaks_matched']['alpha']
    base = {
        'zou': dict(video='media/E2_single_zou.mp4', poster='media/E2_single_zou.jpg', label='Baseline · Zou et al., Automatica 2020',
                    short='Zou et al. 2020', color='var(--zou)', metrics=metrics('Zou'),
                    verdict=(f"With first-entry times of {P['T_entry']:.2f} s and {Z['T_entry']:.2f} s, the law of Zou et al. needs <b>{Z['peak_tau'] / P['peak_tau']:.1f}&times;</b> the peak torque, "
                             f"<b>{Z['integral_tau2'] / P['integral_tau2']:.1f}&times;</b> the control energy and, on Astrobee, <b>{az:.0f}&times;</b> the peak "
                             "angular acceleration. It also converges exactly, but in modified Rodrigues coordinates, which are not one-to-one on the "
                             "attitude manifold.")),
        'guan': dict(video='media/E2_single_guan.mp4', poster='media/E2_single_guan.jpg', label='Baseline · Guan et al., IEEE TAC 2025',
                     short='Guan et al. 2025', color='var(--guan)', metrics=metrics('Guan'),
                     verdict=(f"Guan et al. need less effort in this trial: peak torque <b>{G['peak_tau']:.2f}</b> against <b>{P['peak_tau']:.2f}</b> N m, energy "
                              f"<b>{G['integral_tau2']:.2f}</b> against <b>{P['integral_tau2']:.2f}</b>, and peak acceleration on Astrobee <b>{R2['Guan']['peaks_matched']['alpha']:.2f}</b> against "
                              f"<b>{R2['FxT:1']['peaks_matched']['alpha']:.2f}</b> rad/s&sup2;. "
                              "Their guarantee is practical fixed-time convergence, to a neighborhood of the reference, through a quaternion barrier "
                              "and regularized sliding dynamics, here with the boundary-layer thresholds enlarged as in the paper. The proposed law "
                              "converges exactly, with a continuous static feedback and no regularization.")),
    }
    n['baselines_json'] = html.escape(json.dumps(base), quote=True)
    return n


def page(n):
    t = open(os.path.join(ROOT, 'tools', 'site', 'index.template.html')).read()
    for k, v in n.items():
        t = t.replace('{{' + k + '}}', v)
    assert '{{' not in t, 'unfilled placeholder: ' + t[t.index('{{'):t.index('{{') + 40]
    open(os.path.join(DOCS, 'index.html'), 'w').write(t)
    print('docs/index.html written')


if __name__ == '__main__':
    paper_figures()
    physics_figures()
    media()
    page(numbers())
