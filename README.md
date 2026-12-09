# cargo_mt_dynamics
This repository hosts code for simulating microtubule dynamics and cargo transport on microtubule networks. It is designed to accompany the preprint on "Spatial confinement and feedback-based nucleation drive healthy axonal microtubule organization and
rearrangement after axotomy", by Hannah Scanlon and Veronica Ciocanel.

The repository includes: 
- MT_MinimalModel: Simulation of multiple microtubules with various choices for spatial constraints in an axonal domain. The individual dynamics of the microtubule ends is implemented using the stochastic CTMC model of MT turnover dynamics, based on our prior work in Nelson et al, Bull Math Bio (2024), https://doi.org/10.1007/s11538-024-01279-z. We include this simulation building block for MT dynamics in the repository as well. 
- Implementation of the agent-based model for cargo dynamics (building on the set-up in Chen et al, PLOS ONE 2012, https://doi.org/10.1371/journal.pone.0034919) on static or dynamic MTs.
