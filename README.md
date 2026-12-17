# cargo_mt_dynamics
This repository contains MATLAB models for simulating microtubule dynamics and
cargo transport in axonal systems. It accompanies the preprint "Spatial
confinement and feedback-based nucleation drive healthy axonal microtubule
organization and rearrangement after axotomy," by Hannah Scanlon and Veronica
Ciocanel.

## MT Minimal Model

The minimal microtubule model simulates individual microtubule turnover dynamics at the plus and minus ends of filaments. This stochastic CTMC model accompanies the paper by Nelson, Rolls, Ciocanel, and McKinley, (2024). Minimal Mechanisms of Microtubule Length Regulation in Living Cells. Bulletin of Mathematical Biology, 86, 58. https://doi.org/10.1007/s11538-024-01279-z.

## Axon model

The axon model simulates microtubule organization and cargo transport in a neuronal axon under
healthy and axon injury conditions. It provides code for individual microtubule turnover dynamics in axonal domains
and for agent-based models of cargo dynamics on the generated microtubule networks.

For model setup, running instructions, simulation scenarios, and cargo data
requirements, see [`Axon_Model/README.md`](Axon_Model/README.md).
