# PhysiVolt — Gap-Junction Bioelectric Network Add-on for PhysiCell

**PhysiVolt** is a lightweight, zero-dependency C++11 add-on for [PhysiCell](https://github.com/MathCancer/PhysiCell) that evaluates gap-junction-coupled membrane voltage (\(V_{\text{mem}}\)) directly on live 3D PhysiCell tumor spheroids, compares five explicit electrical contact architectures, writes membrane potential back into `Cell::custom_data` for standard MultiCellDS/SVG workflows, and exports SHA-256-verifiable replay JSONs checked against machine-checked Lean 4 theorems in [LeanBio](https://github.com/fractastical/leanbio).

## Why This Exists

3D multicellular simulators give cell coordinates, radii, and divisions, but **electrical wiring must be assumed**. On the same 3D tumor spheroid, restricting gap-junction coupling to planar layers versus isotropic 3D contacts—or preserving edge count and per-cell degree via Maslov–Sneppen rewiring—dramatically changes core depolarization and can reverse the effect entirely when stimulus direction rotates from lateral (`-x`) to polar (`+z`).

## Dedicated Sample Project

Load, build, and run the bundled 3D spheroid sample project from the PhysiCell root:

```bash
make bioelectric-spheroid-sample
make                    # on macOS with Homebrew GCC: PHYSICELL_CPP=g++-15 make
./bioelectric_spheroid
```

Outputs in `./output/`:
- `bioelectric_replay.json` — keyed integer-ID replay covering all five contact topologies (`full_3d`, `within_layers`, `edge_matched`, `degree_preserving_rewire`, `uncoupled`).
- Standard MultiCellDS XML/MAT snapshots & voltage-colored SVG cross-sections (`membrane_voltage_mV`, `electrical_degree`, `is_voltage_seed` stored in `Cell::custom_data`).

## Formal Verification with Lean 4 (LeanBio / DELPHI)

Every `bioelectric_replay.json` produced by PhysiVolt uses the exact replay schema verified by `scripts/spheroid/check-replay.mjs` against machine-checked Lean 4 theorems (0 `sorry`, standard axioms only):

- **`RC1` (`PassiveRCNetwork.envelope_exit_rules_out`)**: discrete maximum principle — voltages stay within \([\min(V_0, E_{\text{leak}}), \max(V_0, E_{\text{leak}})]\) for any symmetric \(G_{ij} \ge 0\).
- **`RC2` (`PassiveRCNetwork.mean_decay_mismatch_rules_out`)**: topology-invariant exponential decay of spatial mean voltage at \(\tau = C_m / g_{\text{leak}}\).
- **`RC3` (`PassiveRCNetwork.uncoupled_spread_rules_out`)**: zero spurious voltage spread when \(G_{ij} = 0\).
- **`BM3` (`BioelectricMemory.cut_basin_exit_rules_out`)**: one-basin trapping for same-side starts under cubic bistable kinetics (explicitly flags mixed-basin runs as outside theorem hypotheses).

```bash
node /path/to/delphisci/scripts/spheroid/check-replay.mjs ./output/bioelectric_replay.json --tolerance-mv 0.002
```

## Scope & License

- **BSD 3-Clause License** (matching PhysiCell).
- **Epistemic boundary:** PhysiVolt evaluates mathematical passive-RC and cubic-bistable ODEs over simulated PhysiCell geometries. Lean receipts verify solver conformance to stated ODE hypotheses—not that real tumor tissue obeys passive RC or cubic bistable dynamics.
