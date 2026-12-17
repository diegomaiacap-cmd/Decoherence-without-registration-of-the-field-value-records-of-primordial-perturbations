# Primordial records: decoherence vs. registration of primordial perturbations

Code accompanying the paper *"Decoherence without registration of the field value: efficiency and
resolution of records of primordial perturbations"* (Diego Diniz Maia, ORCID 0009-0009-9489-6496).

## Contents

```
gaussian_records/
  core.py      80-digit symplectic (Gauss-Legendre) integrator; Gaussian entropies, Holevo information,
               Adesso-Datta Gaussian discord, resolution-law parameters
  models.py    the three models: constant linear mixing, turning (derivative) coupling,
               gradient-suppressed mixing for zeta
  analytic.py  closed-form predictions of the paper
scripts/       one script per section (results printed and, where noted, saved to results/)
results/       JSON outputs and figures
```

| Script | Paper section | What it reproduces |
| --- | --- | --- |
| 01_asymptotic_rates.py | 5.2 | entropy and record rates vs nu_1 +/- Re nu_2; efficiency at N = 14 |
| 02_closed_form_light.py | 4.3, 5.3 | closed form of the light record (incl. weak mixing); Delta_a; S(F) and S(F|q) rates |
| 03_heavy_closed_form.py | 4.4, 5.4 | heavy closed form; classicalization time; fragment additivity |
| 04_turning_coupling.py | 6.1 | recoherence; turning entropy rate; frozen-record scan; reverse information |
| 05_partial_information.py | 6.2 | partial information plot (pointer q) |
| 06_pointer_optimization.py | 4.6 | optimal Gaussian measurement, Gaussian discord, angular sensitivity |
| 07_resolution_law.py | 4.7 | resolution law vs exact Holevo information |
| 08_zeta_gradient.py | 7.1 | gradient-suppressed coupling for zeta: rate Re nu_e - 1/2 and freezing |
| 09_gravitational_redundancy.py | 7.2 | redundancy of CMB modes from the gravitational floor |
| 10_lemma_identity.py | App. A | exact squeezed-sum identity |
| 11_figures.py | Figs. 1-3 | figures (run 04 and 05 first) |

## Usage

```
pip install -r requirements.txt
python scripts/01_asymptotic_rates.py
...
```

Conventions: H = 1; time in e-folds; rescaled canonical variables q = a^{3/2} s, p = a^{3/2} ds/dt;
vacuum symplectic eigenvalue 1/2; entropies in nats. All numerics use 80-digit arithmetic because
squeezing reaches e^{3N}. Results are reliable up to ~24 e-folds after horizon exit; two
integrations with different time grids differ by up to 0.03 nat at N = 24.

Typical run times on a laptop: 10 s to a few minutes per script (06 and 11 are the slowest).
