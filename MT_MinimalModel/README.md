# Minimal mechanisms of microtubule length regulation

MATLAB code for the stochastic microtubule (MT) growth simulations in:

> Nelson, A. C., Rolls, M. M., Ciocanel, M.-V., & McKinley, S. A. (2024). Minimal Mechanisms of Microtubule Length Regulation in Living Cells. *Bulletin of Mathematical Biology*, 86, 58. https://doi.org/10.1007/s11538-024-01279-z
>
> Preprint: https://arxiv.org/abs/2310.13666

## Model

The script simulates `N` microtubules that share one limited pool of tubulin. Each MT has a plus end and a minus end. Each end switches at random between **growth** and **catastrophe** (shrinking):

- **Tubulin-limited growth:** growth speed follows a Michaelis–Menten-like dependence on free tubulin. If the requested growth in a time step is more than the free tubulin, the free tubulin is shared out in proportion to each end's growth.
- **Delayed recycling:** tubulin released by shrinking MTs becomes available again after an exponentially distributed delay (mean 5 s).
- **Length-dependent catastrophe (optional):** the growth-to-catastrophe rate is `b + gamma*L`. It is calibrated so that it equals the measured rate at the characteristic length `L_0`. With `gamma_param = 0` the rate does not depend on length.
- **Full depolymerization:** an MT that shrinks to zero length is reseeded at its minus-end position with zero length. It stays at zero length until it is rescued.

Time advances in fixed 1 s steps. Within each step, switching times are drawn from exponential distributions, so an end can switch more than once in a step. Model rates that are not fixed by measurements (`alpha`, `Fp5`, the catastrophe-to-growth rates at both ends, and `L_crit`) are derived from the parameterization procedure described in the paper.

## Requirements

- MATLAB R2016b or later (the script uses local functions)
- Statistics and Machine Learning Toolbox (`exprnd`, `gaminv`)

## Usage

Open MATLAB in this folder and run:

```matlab
mt_growth_dynamics
```

A default run (20 MTs, 5 hours of simulated time) takes about a minute. User options at the top of the script:

| Option | Default | Effect |
|---|---|---|
| `save_video` | `1` | Writes an `.mp4` of the MTs, one frame per simulated minute |
| `save_data` | `0` | Saves final MT lengths, states and parameters to `data_SS/` |
| `rng(1)` | commented out | Uncomment for reproducible runs |

### Main parameters

| Parameter | Default | Meaning |
|---|---|---|
| `N` | 20 | Number of MTs |
| `L_star` | 35 µm | Target steady-state length |
| `L_0` | `L_star` | Characteristic length for length-dependent catastrophe |
| `gamma_param` | 0 | Slope of length-dependent catastrophe (1/(µm·min)) |
| `T_tot` | `150*N` µm | Total tubulin (must be ≥ `N*L_star`) |
| `tmax` | 300 min | Simulation length |
| `burnin` | 120 min | Start of the window for post-burn-in statistics |
| `limited_polydepoly` | 1 | 1 = tubulin-limited growth, 0 = unlimited |

The measured speeds and growth durations for the plus and minus ends are set in the "Experimentally informed parameters" section.

## Outputs

The script prints `L_crit` and `rho`, then a summary after the run. These variables stay in the workspace:

| Variable | Contents |
|---|---|
| `xmin`, `xplus` | Minus- and plus-end positions (`N` × time) |
| `leng_mt` | MT lengths (`N` × time) |
| `tub_free`, `tub_unavailable` | Free tubulin, and released tubulin still in the recycling delay |
| `exit_stateplus_time`, `exit_stateminus_time` | End states over time (1 = growth, 2 = catastrophe) |
| `pi_g` | Number of plus ends in growth over time |
| `mt_lifespanmat` | Times between full depolymerizations (min) |
| `sw` | Emergent switching rates (1/min) with 95% intervals, for the whole run and after burn-in (`_bi`) |
| `speeds_*_lifespan[_bi]` | Mean speed of each growth (`g`) and catastrophe (`c`) period, by end |
| `final_length`, `final_velocity_plus`, `final_velocity_minus`, `final_pig` | Averages after burn-in |

## Citation

If you use this code, please cite the paper above.
