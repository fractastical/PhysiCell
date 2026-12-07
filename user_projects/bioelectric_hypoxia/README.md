# `bioelectric_hypoxia` — 3D Hypoxia + PhysiVolt Grammar Model

Direct 3D bioelectric extension of Model 1 (`user_projects/hypoxia`) from
[`PhysiCell-Models/grammar_samples`](https://github.com/PhysiCell-Models/grammar_samples)
(Johnson et al., 2025, DOI `10.5281/zenodo.16285252`).

- Preserves all 8 original `tumor` and `motile tumor` oxygen/pressure Hill grammar rules verbatim in `config/cell_rules.csv`.
- Adds 5 bidirectional `PhysiVolt` bioelectric grammar rules (`oxygen` $\to$ `custom:depolarizing_current_pA` and `custom:gj_conductance_scale`; `custom:depolarization_mV` $\to$ `transform to motile tumor` and `migration speed`).
- Exports a Lean-verifiable 5-topology `PassiveRC` replay (`output/bioelectric_replay.json`) on the evolved 3D tumor spheroid using configurable z-slab tolerance (`physivolt_within_layer_dz_um = 5.0 um`).

## Build, Run & Verify with Lean 4

```bash
make load PROJ=bioelectric_hypoxia
make -j8            # on macOS with Homebrew GCC: PHYSICELL_CPP=/opt/homebrew/bin/g++-15 make -j8
./bioelectric_hypoxia
node /path/to/delphisci/scripts/spheroid/check-replay.mjs ./output/bioelectric_replay.json --tolerance-mv 0.002
```
