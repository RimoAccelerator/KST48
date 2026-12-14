[English](README.md) | [简体中文](README_CN.md)

# PincerCo singlet/triplet MECP with xTB

This example uses the 44-atom Co pincer complex from `PincerCo.log` to test the
xTB interface. The initial geometry is the optimized singlet structure.

Input highlights:

```
program = xtb
xtb_comm = /opt/xtb/bin/xtb
charge = 0
mult1 = 1
mult2 = 3
opt_method = pure
initial_hessian_scale = 0.5
max_step_size = 0.2
max_steps = 300
```

The convergence thresholds are loosened for xTB:

```
dE_thresh = 0.005
rms_g_thresh = 0.002
max_g_thresh = 0.003
rms_thresh = 0.005
max_dis_thresh = 0.01
```

Run it with:

```
python3 kst48.py inp
```

With xTB 6.8.0 (GFN2-xTB) and pure BFGS (`initial_hessian_scale = 0.5`)
the MECP converges in 77 steps. The converged geometry is in
`converged_cp.xyz` (E_A = -71.0849187924 Eh, E_B = -71.0822524574 Eh,
dE = -0.072555 eV).

Optimizer comparison for this case (same thresholds and `max_step_size`):

| method | steps |
|---|---:|
| pure BFGS, s=0.5 | 77 |
| pure BFGS, s=1 | 115 |
| hybrid PSB+GDIIS, pre-step s=15 | 144 |
| hybrid PSB+GDIIS, pre-step s=1 | 163 |
| hybrid BFGS+GDIIS, s=1 or 15 | not converged (301) |
| pure GDIIS | not converged (301) |

The default `max_step_size = 0.1` was too small for this floppy 44-atom
complex; 0.2 is used here. The default KST48 thresholds are also too tight for
xTB, hence the values above. Hybrid is generally the safest choice, but this
large xTB case is much faster with pure BFGS and a soft initial Hessian.

Files in this directory follow the other tutorial examples:

* `inp` — the KST48 input used here (pure BFGS, s=0.5)
* `PincerCo.log` — the original Gaussian log used as the geometry source
* `kst48.py`, `kst48.out` — the program and its screen output (77 steps)
* `JOBS/` — all step inputs and outputs
* `77_A.xyz`, `77_B.xyz`, `77_A.log`, `77_B.log`, `77_A.engrad`,
  `77_B.engrad`, `77.xyz` — the converged step
* `xtbrestart` — the xTB restart file from the converged step
* `converged_cp.xyz` — the converged MECP geometry
