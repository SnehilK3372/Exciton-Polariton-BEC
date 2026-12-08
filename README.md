# Exciton-polariton Josephson junction

[![CI](https://github.com/SnehilK3372/Exciton-Polariton-BEC/actions/workflows/ci.yml/badge.svg)](https://github.com/SnehilK3372/Exciton-Polariton-BEC/actions/workflows/ci.yml)

Two independent C++17 solvers that reproduce the figures of Abbarchi *et al.*, ["Macroscopic quantum self-trapping and Josephson oscillations of exciton polaritons"](https://doi.org/10.1038/nphys2609), *Nature Physics* **9**, 275 (2013) ([arXiv:1212.5467](https://arxiv.org/abs/1212.5467)).

Two polariton condensates in coupled micropillars exchange particles by tunnelling. Depending on whether tunnelling or interactions dominate, they show Rabi oscillations, the a.c. Josephson effect, anharmonic oscillations or macroscopic self-trapping. Because polaritons decay, interactions weaken over time, and a self-trapped state is released into oscillations with a π phase.

![Fig. 3c: self-trapping, then release into π-oscillations as the population decays](docs/img/fig3c_selftrapping.png)

## Two solvers, one answer

| | Model | Method |
|---|---|---|
| [`CN/`](CN) | Two coupled driven-dissipative Gross–Pitaevskii equations for $\psi_L, \psi_R$ | Crank–Nicolson with a fixed-point corrector for the nonlinear term, $\Delta t = 0.1$ fs |
| [`DP/`](DP) | Josephson equations for the imbalance $z$ and phase $\phi$ | Dormand–Prince 5(4), adaptive step, rtol $10^{-9}$, atol $10^{-11}$ |

They share no code, so agreement checks both. `validate.py` compares them:

| Regime | max $\lvert z_{CN} - z_{DP} \rvert$ | $\lvert \Delta\phi_{\text{final}} \rvert$ |
|---|---:|---:|
| Rabi | $1.5 \times 10^{-4}$ | $1.2 \times 10^{-9}$ rad |
| a.c. Josephson | $1.4 \times 10^{-3}$ | $1.5 \times 10^{-8}$ rad |
| Anharmonic | $3.9 \times 10^{-4}$ | $8.4 \times 10^{-8}$ rad |
| Self-trapping | $7.7 \times 10^{-4}$ | $5.1 \times 10^{-9}$ rad |

Most of the $z$ difference comes from linearly interpolating the adaptive solver's sparse output (about 500 points) onto the fixed grid.

Other checks the CN solver reports:

- **Decay:** total population follows $e^{-t/\tau}$ to a relative error of at most $1.0 \times 10^{-8}$.
- **Corrector:** the nonlinear fixed-point iteration converges to $10^{-12}$ in 2–3 iterations per step.
- **Speed:** all four runs (3.2 million steps) take 0.6 s on one core.

## The model

**CN** integrates, with total population normalised so that $N_T(0) = 1$:

$$
i\hbar\,\frac{d\psi_{L}}{dt} = \left(E_{L}^{0} + U N_T(0)\,\lvert\psi_{L}\rvert^{2} - \frac{i\hbar}{2\tau}\right)\psi_{L} - J\,\psi_{R}
$$

and the same equation with $L \leftrightarrow R$.

**DP** integrates the Madelung form. With $z = (N_L - N_R)/N_T$, $\phi = \theta_R - \theta_L$, time in units of $\hbar/2J$, $\Lambda(s) = \Lambda_0 e^{-\gamma s}$ and $\Delta\epsilon = (E_L^0 - E_R^0)/2J$:

$$
\dot z = \sqrt{1 - z^{2}}\,\sin\phi, \qquad
\dot\phi = -\Delta\epsilon - \Lambda(s)\,z - \frac{z}{\sqrt{1 - z^{2}}}\cos\phi
$$

Self-trapping needs $\lvert z(0) \rvert > z^{*} = \dfrac{2}{\Lambda}\sqrt{\Lambda - 1}$, which exists only for $\Lambda > 1$. Both programs print $z^{*}$ for each run.

## Regimes reproduced

All runs use $J = 0.1$ meV, $\tau = 30$ ps and 80 ps of evolution.

| Regime | Paper | $\Lambda_0 = U N_T(0)/2J$ | $z(0)$ | $\Delta E$ | What happens |
|---|---|---:|---:|---:|---|
| Rabi oscillations | Fig. 1c | 0 | 0.45 | 0 | $z$ swings between $\pm 0.45$ |
| a.c. Josephson | Fig. 1f | 0 | 0.20 | 0.35 meV | The phase winds freely: $15.6\pi$ (about 7.8 turns) in 80 ps |
| Anharmonic oscillations | Fig. 2c | 6.0 | 0.62 | 0 | Below $z^{*} = 0.745$, so $z$ oscillates through 0 |
| Self-trapping → π-oscillations | Fig. 3c | 5.5 | 0.98 | 0 | Above $z^{*} = 0.771$: trapped, then released after about 31 ps |

| Rabi (Fig. 1c) | Anharmonic (Fig. 2c) |
|---|---|
| ![Rabi oscillations](docs/img/fig1c_rabi.png) | ![Anharmonic oscillations](docs/img/fig2c_anharmonic.png) |

The notebooks also reproduce supplementary figures 5b and 6.

## Run it

```bash
(cd CN && g++ -O2 -std=c++17 polariton_cn.cpp -o polariton_cn && ./polariton_cn)
(cd DP && g++ -O2 -std=c++17 polariton_dp.cpp -o polariton_dp && ./polariton_dp)
python validate.py                     # needs numpy
```

Each solver writes one CSV per regime (`t_ps, z, phi, Lambda_t`). `CN/plot_generation.ipynb` and `DP/plot_generation.ipynb` draw the figures (numpy, pandas, matplotlib).

## Files

| Path | Contents |
|---|---|
| `CN/polariton_cn.cpp` | Crank–Nicolson solver for the two-mode GP equations |
| `DP/polariton_dp.cpp` | Dormand–Prince solver for the $(z, \phi)$ equations |
| `*/plot_generation.ipynb` | Figure notebooks, with outputs |
| `validate.py` | Cross-check between the two solvers |
| `docs/img/` | Figures used in this README |
