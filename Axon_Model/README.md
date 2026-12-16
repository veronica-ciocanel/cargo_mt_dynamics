# Axon MT and cargo simulations

This folder contains the microtubule (MT) dynamics driver, two cargo
simulation drivers, and the helper functions they use.

## Simulation drivers

- `MT_axon_exec.m` simulates MT dynamics. Set `simulation_set` to `healthy`,
  `proximal`, or `distal` near the top of the file. The healthy case uses a
  100 by 10 µm domain; proximal and distal injury cases use a 250 by 10 µm
  domain with a 100 µm injury zone. Set `save_data = 1` to save the MT tracks.
- `cargo_ABM_dynamic_periodic.m` simulates cargo in the healthy, periodic
  domain (100 by 10 µm) for 2 minutes.
- `cargo_ABM_dynamic_trap.m` simulates cargo in the proximal or distal injury
  domain (250 by 10 µm) for 10 minutes after axotomy. Set `proximal = 1` for
  proximal MT input or `proximal = 0` for distal MT input.

Run `MT_axon_exec.m` first for the matching scenario. The cargo drivers do not
load or include pre-generated MT `.mat` files. Instead, each has a **USER
INPUT REQUIRED** block where the user must provide the appropriate MT endpoint
data (and angles for the periodic simulation). The scripts stop with an
informative error until those inputs are supplied.

## Cargo input data

Prepare data in MATLAB as arrays with MTs along dimension 1, consecutive
one-second samples along dimension 2, and independent MT realizations along
dimension 3. Endpoint coordinates are in microns.

### Healthy periodic simulation

Supply `xmin_hr6`, `ymin_hr6`, `xplus_hr6`, `yplus_hr6`, and `mtangle_hr6`.
All arrays must have matching size `numMT-by-121-by-numTrials`, covering
0 through 120 seconds (inclusive). `mtangle_hr6` contains MT angles in
degrees; derive it at each time point from the endpoints using
`atan2d(yplus_hr6-ymin_hr6, xplus_hr6-xmin_hr6)`. Use a suitable 2-minute
segment of the healthy MT tracks (for example, a steady-state segment) and
put these arrays in the periodic driver's input block. The healthy MT
scenario in `MT_axon_exec.m` uses a 100 by 10 µm domain.

### Proximal or distal trap simulation

Supply `xmin_postax`, `ymin_postax`, `xplus_postax`, and `yplus_postax`.
All arrays must have matching size `numMT-by-601-by-numTrials`, covering
axotomy through 10 minutes post-axotomy (inclusive), sampled once per second.
In the current `MT_axon_exec.m` settings, axotomy occurs at 60 minutes, so
these samples correspond to indices 3601 through 4201 in its one-second
`xmin_track`, `ymin_track`, `xplus_track`, and `yplus_track` outputs (MATLAB
one-based indexing). Repeat the MT simulation to obtain additional
realizations if desired, and combine them along dimension 3. Use proximal
input with `proximal = 1`, or distal input with `proximal = 0`.

The MT domain for both injury scenarios is 250 by 10 µm, matching the trap
cargo domain. The proximal injury boundary is at the right edge; the distal
injury boundary is at the left edge.

## Running

1. Select the scenario and enable saving in `MT_axon_exec.m`.
2. Run the MT simulation and prepare its outputs in the array format described
   above.
3. Paste or otherwise assign those arrays in the matching cargo driver's
   **USER INPUT REQUIRED** block.
4. Run the desired cargo driver from MATLAB. Cargo outputs are controlled by
   the `save_data` and `video` options in each cargo script.

Add the `functions` folder to the MATLAB path if running helper functions
independently; each driver adds it automatically when run as a script.
