# `bioelectric_epi_caf` — Grammar-Coupled Bioelectric Tumor–CAF Spheroid Model

A PhysiCell Cell Behavior Hypothesis Grammar (CBHG v3.0) user project coupling the
[`PhysiVolt`](../../addons/PhysiVolt/README.md) gap-junction bioelectric network solver
with a 3D epithelial/mesenchymal tumor + cancer-associated fibroblast (CAF) invasion model.

- **Grammar lineage:** extends the declarative `cell_rules.csv` pattern from
  [`PhysiCell-Models/grammar_samples`](https://github.com/PhysiCell-Models/grammar_samples)
  (`epi_caf_invasion`, Johnson et al., 2025, DOI `10.5281/zenodo.16285252`).
- **Empirical geometry & perturbation inspiration:** Mehta et al. (2025, TU Delft / Leiden UMC / Oncode Institute,
  DOI [`10.4121/c8025882-83fb-4d4f-bf20-80789cb5e776.v2`](https://doi.org/10.4121/c8025882-83fb-4d4f-bf20-80789cb5e776.v2), CC BY 4.0) —
  comparing **1:1 heterospheroids** (`geometry_mode=heterospheroid`) vs. **separated MCF7 + CAF spheroids**
  (`geometry_mode=separated_spheroids`) and **MMP inhibition** (`bb94_mmp_inhibition=true`).

> **Epistemic notice:** Mehta et al. (2025) measures 3D spheroid morphology, invasion, and collagen remodeling
> (`mCherry`, `H2B-GFP`, reflection microscopy) and contains **no membrane voltage ($V_{\text{mem}}$) or
> gap-junction recordings**. All bioelectric grammar rules in `config/cell_rules.csv` are pre-registered
> model hypotheses awaiting direct voltage imaging.

## Bidirectional Bioelectric Grammar (`config/cell_rules.csv`)

Because PhysiCell's `Hill_response_function(s, half_max, hill_power)` clamps `s < 1e-16` to `0.0`,
`PhysiVolt::step_live_bioelectricity` exposes non-negative `custom:depolarization_mV`
(`max(0, V_m - V_rest)`) and `custom:electrical_degree`, and reads grammar-controlled
`custom:gj_conductance_scale` (symmetric edge weight $G_{ij} = G_0 \sqrt{s_i s_j}$) and
`custom:depolarizing_current_pA`:

- **Microenvironment $\to$ Bioelectricity:** `oxygen` decreases `custom:depolarizing_current_pA` (hypoxic depolarization) and increases `custom:gj_conductance_scale` (normoxic coupling).
- **Bioelectricity $\to$ Cell Fate:** `custom:depolarization_mV` increases `cycle entry`, `transform to mesenchymal_tumor`, and `migration speed`, and modulates fibroblast `custom:gj_conductance_scale`.

## Build, Run & Verify with Lean 4

```bash
make load PROJ=bioelectric_epi_caf
make -j8           # on macOS with Homebrew GCC: PHYSICELL_CPP=/opt/homebrew/bin/g++-15 make -j8
./bioelectric_epi_caf

# Verify the exported final-tissue PassiveRC replay against Lean 4 theorems (RC1-RC3):
node /path/to/delphisci/scripts/spheroid/check-replay.mjs ./output/bioelectric_replay.json --tolerance-mv 0.002
```
