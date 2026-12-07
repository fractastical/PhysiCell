/*
###############################################################################
# PhysiVolt — Gap-Junction Bioelectric Network Add-on for PhysiCell           #
#                                                                             #
# BSD 3-Clause License (matching PhysiCell / MathCancer).                     #
# Copyright (c) 2026, Delphi / LeanBio & Anatomical Compiler Collaboration    #
#                                                                             #
# Computes passive RC and cubic bistable membrane-potential dynamics over     #
# PhysiCell 3D cell contact graphs, supports explicit topology controls       #
# (full 3D, within-layer, equal-edge thinned, degree-preserving rewire, and   #
# uncoupled), writes voltage fields back to Cell::custom_data, and exports    #
# SHA-256-verifiable JSON replays directly consumable by LeanBio / DELPHI's   #
# check-replay.mjs (PassiveRCNetwork RC1-RC3 and BioelectricMemory BM3).      #
###############################################################################
*/

#ifndef __PhysiVolt_h__
#define __PhysiVolt_h__

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "../../core/PhysiCell.h"

namespace PhysiVolt {

struct Edge {
    int a;
    int b;
};

enum class Kinetics {
    PassiveRC,
    CubicBistable
};

struct Parameters {
    Kinetics kinetics = Kinetics::PassiveRC;

    // Membrane RC parameters (SI + mV)
    double rest_mV = -70.0;        // E_leak for PassiveRC (or resting well for CubicBistable)
    double start_mV = -38.0;       // Initial depolarized patch voltage
    double capacitance_F = 1.0e-11;
    double leak_S = 2.0e-11;       // tau = C_m / g_leak = 0.5 s
    double coupling_S = 7.5e-10;   // G_ij / C_m = 75 s^-1

    // Cubic bistable parameters matching anatomical-compiler/generate_bistable.py:
    // dV/dt = -gain * (V - low)*(V - thresh)*(V - depol) + (G/Cm)*sum(Vj - Vi)
    // If bistable_gain_per_mV2_s <= 0, derived analytically as
    // (leak_S / capacitance_F) / ((low - thresh) * (low - depol)) (~0.001932367 mV^-2 s^-1).
    double bistable_low_mV = -65.0;
    double bistable_thresh_mV = -42.0;
    double bistable_depol_mV = -20.0;
    double bistable_gain_per_mV2_s = 0.0;

    // Contact-graph construction (matches passive_model.py CONTACT_FACTOR = 1.06)
    double contact_radius_factor = 1.06;
    double within_layer_dz_um = 0.01;
    uint32_t control_seed = 713;
    int rewire_swaps_per_edge = 10;

    // Stimulus & readout selection
    std::string stimulus_direction = "side-minus-x"; // "side-minus-x" or "pole-plus-z"
    int seed_count = 42;
    double core_radius_fraction = 0.25;

    // Electrical integration grid
    double electrical_duration_s = 0.8;
    int num_frames = 101;          // 0.000 s to 0.800 s in 0.008 s steps
    double max_rk4_dt_s = 0.00025; // Sub-step for high-accuracy RK4 (<1e-4 mV vs matrix exp)

    // Live bidirectional PhysiCell coupling controls (defaults preserve full 3D active behavior)
    std::string live_topology = "full_3d"; // "full_3d", "within_layers", "edge_matched_3d", or "uncoupled"
    double live_current_scale = 1.0;       // 0.0 = hyperpolarized clamp (Kir2.1 control), 1.0 = native hypoxic drive
};

struct GraphSet {
    std::vector<Edge> full_3d;
    std::vector<Edge> within_layers;
    std::vector<Edge> edge_matched;
    std::vector<Edge> degree_preserving_rewire;
    std::vector<Edge> uncoupled;
};

struct TraceResult {
    std::string id;
    std::vector<Edge> edges;
    std::vector<std::vector<double> > frames_mV; // [frame][cell_idx]
    std::vector<double> core_mean_delta_mV;      // [frame]
    double peak_core_delta_mV = 0.0;
    double peak_time_s = 0.0;
    int new_threshold_crossings = 0;             // For bistable mode
};

struct ExperimentResult {
    Parameters params;
    std::vector<int> cell_ids;                   // Exact integer PhysiCell Cell::ID
    std::vector<std::vector<double> > cell_xyz;
    std::vector<double> cell_radii;
    std::vector<int> cell_types;
    std::vector<int> seed_indices;
    std::vector<int> core_indices;
    std::vector<double> time_seconds;

    TraceResult full_3d;
    TraceResult within_layers;
    TraceResult edge_matched;
    TraceResult degree_preserving_rewire;
    TraceResult uncoupled;
};

// Build undirected full-3D contact graph and all topology controls from live PhysiCell cells.
GraphSet build_contact_graphs(
    const std::vector<PhysiCell::Cell*>& cells,
    const Parameters& params
);

// Select surface stimulus seeds along -X or +Z and central core cells (r <= fraction * R_max).
void select_seeds_and_core(
    const std::vector<PhysiCell::Cell*>& cells,
    const Parameters& params,
    std::vector<int>& out_seeds,
    std::vector<int>& out_core
);

// Solve voltage trajectory on a single graph with sub-stepped RK4.
TraceResult solve_trace(
    const std::string& id,
    int n_cells,
    const std::vector<Edge>& edges,
    const std::vector<int>& seed_indices,
    const std::vector<int>& core_indices,
    const std::vector<double>& time_seconds,
    const Parameters& params
);

// Run full 5-topology comparison on the current PhysiCell cell population.
ExperimentResult run_topology_experiment(
    const std::vector<PhysiCell::Cell*>& cells,
    const Parameters& params
);

struct LiveStepSummary {
    int num_cells = 0;
    int num_edges = 0;
    int heterotypic_edges = 0;
    double mean_voltage_mV = -70.0;
    double max_depolarization_mV = 0.0;
    double mean_depolarization_mV = 0.0;
    double mean_gj_scale = 1.0;
};

// Advance live Cell::custom_data membrane voltages on the current 3D contact graph.
// Reads custom:membrane_voltage_mV, custom:gj_conductance_scale (default 1.0), and
// custom:depolarizing_current_pA (default 0.0); writes updated custom:membrane_voltage_mV,
// non-negative custom:depolarization_mV (for PhysiCell Hill grammar rules), and
// custom:electrical_degree. Edge conductance is symmetric: G_ij = G_0 * sqrt(s_i * s_j).
LiveStepSummary step_live_bioelectricity(
    const std::vector<PhysiCell::Cell*>& cells,
    const Parameters& params,
    double duration_s
);

// Copy a chosen frame's voltages & electrical degrees into Cell::custom_data for SVG/MultiCellDS output.
void write_to_cell_custom_data(
    const std::vector<PhysiCell::Cell*>& cells,
    const TraceResult& trace,
    const std::vector<int>& seed_indices,
    int frame_index,
    double rest_mV = -70.0
);

// Export fixed-replay.json format directly compatible with delphisci/scripts/spheroid/check-replay.mjs.
bool export_replay_json(
    const ExperimentResult& result,
    const std::string& filepath
);

} // namespace PhysiVolt

#endif
