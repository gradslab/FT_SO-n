# Continuous Finite-Time and Fixed-Time Control on SO(n)

Adeel Akhtar, Sajid Saleem and Eric Feron. *Manuscript in preparation.*

**Project page: https://gradslab.github.io/FT_SO-n/**

<p align="center"><img src="physics/results/gifs/E4_astrobee_pair_so4_beta0.gif" width="720" alt="two Astrobees driven as one SO(4) system"></p>

## Key idea

A chart $\xi = \alpha(R)$ turns the rotational dynamics on SO(n), $n \ge 2$, into $m = n(n-1)/2$ double integrators, so
a Euclidean finite-time or fixed-time law can be reused. A globally stabilizing Euclidean law does not know the chart,
though. If the chart image is a proper subset of $\mathbb{R}^m$, such as the ball $\|\xi\| < \pi$ of the logarithmic
chart on SO(3), closed-loop trajectories can leave it and the attitude controller stops being defined. Under any
continuous Euclidean law, an open chart image with unrestricted velocities is invariant if and only if it is all of
$\mathbb{R}^m$.

Full-image charts, such as the Cayley chart and a radial family around it, cover every rotation without eigenvalue $-1$,
which is a set of full measure. Through any of them, each continuous law that stabilizes the double integrators globally
in finite or fixed time becomes a continuous attitude law, with no switching and no reset. Its settling time from a
state equals that of the Euclidean law from the corresponding chart state. The chart then becomes a design knob that
shapes transients and control effort. For radial charts and homogeneous finite-time laws, its effect on the settling
time from rest is predicted in closed form.

## In a physics engine

The paper's controllers, ported line by line from its MATLAB code, drive simulated models of real platforms in Drake,
with their published mass properties and actuator limits. The limits are met by exact time rescaling, never by saturation.

| | |
|:-:|:-:|
| <img src="physics/results/gifs/E2_astrobee_benchmark_4laws.gif" width="420"><br>**Four laws on Astrobee.** The proposed laws against Zou et al. and Guan et al., first-entry times approximately matched. | <img src="physics/results/gifs/E1_cubesat_chart_comparison.gif" width="420"><br>**Chart as a knob.** A 3U CubeSat with reaction wheels, one law and two charts. The measured settling-time ratio matches the closed-form prediction. |
| <img src="physics/results/gifs/E3_astrobee_so3_tracking.gif" width="420"><br>**Tracking in the ISS.** Astrobee follows the paper's moving reference with the fixed-time law. | <img src="physics/results/gifs/E4_astrobee_pair_so4_beta0p04.gif" width="420"><br>**SO(4) as two rigid bodies.** The pair of unit quaternions (p, q) acts on $\mathbb{R}^4$ by $x \mapsto p\,x\,\bar q$, so one SO(4) law drives two Astrobees. |

In the paper's single benchmark trial, with first-entry times of 4.99 s and 5.22 s, the proposed fixed-time law needs
11.7 times less peak torque and 16.3 times less control energy than the exact fixed-time law of Zou et al. Guan et al.
need less effort than the proposed law in that trial, with a practical rather than exact fixed-time guarantee. A single
trial does not establish uniform superiority. Numbers for every run are in
[`physics/results/SUMMARY.md`](physics/results/SUMMARY.md).

## Figures of the paper

`matlab/reproduce_paper.m` regenerates the five figures and the benchmark table of the manuscript from initial
conditions alone.

| | |
|:-:|:-:|
| <img src="docs/figs/paper_fig1.png" width="400"><br>Fig. 1. Euclidean laws leave the logarithmic chart. | <img src="docs/figs/paper_fig2.png" width="400"><br>Fig. 2. Radial charts order the settling times. |
| <img src="docs/figs/paper_fig3.png" width="400"><br>Fig. 3. Acceleration near the excluded set. | <img src="docs/figs/paper_fig4.png" width="400"><br>Fig. 4. Fixed-time stabilization on SO(4). |

<p align="center"><img src="docs/figs/paper_fig5.png" width="760"><br>Fig. 5. Benchmark against Zou et al. and Guan et al. with approximately matched first-entry times.</p>

## Repository

```
matlab/    the paper's MATLAB package: figures, table, controllers           (README inside)
physics/   Drake experiments on a CubeSat and NASA Astrobee, gates, GIFs     (README inside)
tools/     builds the project page from the outputs (no number typed by hand)
docs/      the project page
```

## Reproduce

```bash
git clone https://github.com/gradslab/FT_SO-n.git && cd FT_SO-n

# figures and table of the paper (MATLAB R2024b or newer, about four minutes)
(cd matlab && matlab -batch reproduce_paper)

# physics-engine results (Python 3.12, Drake 1.46, ffmpeg)
python3 -m pip install -r physics/requirements.txt
bash physics/reproduce.sh

# project page
python3 tools/build_site.py
```

## Citation

The manuscript is in preparation. A citation entry will be added when it is public.

## Credits

Astrobee meshes and the ISS interior are from NASA [astrobee_media](https://github.com/nasa/astrobee_media)
(Apache-2.0 and NASA Media Usage Guidelines). The CubeSat bus is the NASA 3D Resources model "CubeSat - MiRaTA" (NASA/Christopher R. Meaney). Details are in
[`physics/assets/THIRD_PARTY.md`](physics/assets/THIRD_PARTY.md). No endorsement by NASA is implied.
