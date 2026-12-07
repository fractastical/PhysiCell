/*
###############################################################################
# PhysiVolt — Gap-Junction Bioelectric Network Add-on for PhysiCell           #
# BSD 3-Clause License (matching PhysiCell / MathCancer).                     #
###############################################################################
*/

#include "./PhysiVolt.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <set>

namespace PhysiVolt {

namespace {

inline double dist3(const std::vector<double>& a, const std::vector<double>& b) {
    const double dx = a[0] - b[0];
    const double dy = a[1] - b[1];
    const double dz = a[2] - b[2];
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

inline uint64_t edge_key(int u, int v) {
    if (u > v) std::swap(u, v);
    return (static_cast<uint64_t>(static_cast<uint32_t>(u)) << 32) |
           static_cast<uint64_t>(static_cast<uint32_t>(v));
}

// Maslov-Sneppen degree-preserving double-edge swap on an undirected simple graph.
std::vector<Edge> maslov_sneppen_rewire(
    const std::vector<Edge>& base_edges,
    uint32_t seed,
    int swaps_per_edge
) {
    std::vector<Edge> edges = base_edges;
    const size_t m = edges.size();
    if (m < 2) return edges;

    std::set<uint64_t> present;
    for (size_t i = 0; i < m; ++i) {
        present.insert(edge_key(edges[i].a, edges[i].b));
    }

    std::mt19937 rng(seed);
    std::uniform_int_distribution<size_t> pick(0, m - 1);
    std::uniform_int_distribution<int> coin(0, 1);

    const size_t total_attempts = m * static_cast<size_t>(std::max(1, swaps_per_edge));
    for (size_t attempt = 0; attempt < total_attempts; ++attempt) {
        size_t i = pick(rng);
        size_t j = pick(rng);
        if (i == j) continue;

        int a = edges[i].a, b = edges[i].b;
        int c = edges[j].a, d = edges[j].b;
        if (coin(rng)) std::swap(c, d);

        // Must have 4 distinct vertices to avoid self-loops / parallel edges
        if (a == c || a == d || b == c || b == d) continue;

        uint64_t k1 = edge_key(a, d);
        uint64_t k2 = edge_key(c, b);
        if (present.count(k1) || present.count(k2)) continue;

        present.erase(edge_key(a, b));
        present.erase(edge_key(c, d));
        present.insert(k1);
        present.insert(k2);

        edges[i] = { std::min(a, d), std::max(a, d) };
        edges[j] = { std::min(c, b), std::max(c, b) };
    }
    return edges;
}

inline double effective_bistable_gain(const Parameters& p) {
    if (p.bistable_gain_per_mV2_s > 0.0) return p.bistable_gain_per_mV2_s;
    const double leak_rate = p.leak_S / p.capacitance_F;
    const double denom = (p.bistable_low_mV - p.bistable_thresh_mV) *
                         (p.bistable_low_mV - p.bistable_depol_mV);
    return (denom != 0.0) ? (leak_rate / denom) : 0.001932367149758454;
}

void compute_rhs(
    const std::vector<double>& v,
    const std::vector<Edge>& edges,
    const Parameters& p,
    std::vector<double>& dvdt
) {
    const size_t n = v.size();
    const double leak_rate = p.leak_S / p.capacitance_F;         // s^-1
    const double coup_rate = p.coupling_S / p.capacitance_F;     // s^-1

    if (p.kinetics == Kinetics::PassiveRC) {
        for (size_t i = 0; i < n; ++i) {
            dvdt[i] = -leak_rate * (v[i] - p.rest_mV);
        }
    } else {
        // Cubic bistable drift matching anatomical-compiler/generate_bistable.py:
        // -cubic_scale * (V - LOW_MV)*(V - THRESHOLD_MV)*(V - HIGH_MV)
        const double gain = effective_bistable_gain(p);
        for (size_t i = 0; i < n; ++i) {
            const double vi = v[i];
            dvdt[i] = -gain *
                      (vi - p.bistable_low_mV) *
                      (vi - p.bistable_thresh_mV) *
                      (vi - p.bistable_depol_mV);
        }
    }

    for (size_t e = 0; e < edges.size(); ++e) {
        const int a = edges[e].a;
        const int b = edges[e].b;
        const double flux = coup_rate * (v[b] - v[a]);
        dvdt[a] += flux;
        dvdt[b] -= flux;
    }
}

void compute_rhs_weighted(
    const std::vector<double>& v,
    const std::vector<Edge>& edges,
    const std::vector<double>& edge_scale,
    const std::vector<double>& current_pA,
    const Parameters& p,
    std::vector<double>& dvdt
) {
    const size_t n = v.size();
    const double leak_rate = p.leak_S / p.capacitance_F;         // s^-1
    const double coup_rate = p.coupling_S / p.capacitance_F;     // s^-1
    // I[pA] * 1e-12 A / C_m[F] * 1e3 mV/V = I[pA] * 1e-9 / C_m[F] (mV/s)
    const double pA_to_mV_per_s = 1.0e-9 / p.capacitance_F;

    if (p.kinetics == Kinetics::PassiveRC) {
        for (size_t i = 0; i < n; ++i) {
            dvdt[i] = -leak_rate * (v[i] - p.rest_mV) + pA_to_mV_per_s * current_pA[i];
        }
    } else {
        const double gain = effective_bistable_gain(p);
        for (size_t i = 0; i < n; ++i) {
            const double vi = v[i];
            dvdt[i] = -gain *
                      (vi - p.bistable_low_mV) *
                      (vi - p.bistable_thresh_mV) *
                      (vi - p.bistable_depol_mV)
                      + pA_to_mV_per_s * current_pA[i];
        }
    }

    for (size_t e = 0; e < edges.size(); ++e) {
        const int a = edges[e].a;
        const int b = edges[e].b;
        const double flux = coup_rate * edge_scale[e] * (v[b] - v[a]);
        dvdt[a] += flux;
        dvdt[b] -= flux;
    }
}

void write_edge_array(std::ofstream& out, const std::vector<Edge>& edges) {
    out << "[";
    for (size_t i = 0; i < edges.size(); ++i) {
        if (i) out << ",";
        out << "[" << edges[i].a << "," << edges[i].b << "]";
    }
    out << "]";
}

void write_frames_array(std::ofstream& out, const std::vector<std::vector<double> >& frames) {
    out << "[";
    out << std::fixed << std::setprecision(6);
    for (size_t f = 0; f < frames.size(); ++f) {
        if (f) out << ",";
        out << "[";
        const std::vector<double>& row = frames[f];
        for (size_t i = 0; i < row.size(); ++i) {
            if (i) out << ",";
            out << row[i];
        }
        out << "]";
    }
    out << "]";
}

} // namespace

GraphSet build_contact_graphs(
    const std::vector<PhysiCell::Cell*>& cells,
    const Parameters& params
) {
    GraphSet gs;
    const int n = static_cast<int>(cells.size());

    // 1. Full 3D geometric contact graph (symmetric, undirected)
    for (int i = 0; i < n; ++i) {
        const double ri = cells[i]->phenotype.geometry.radius;
        for (int j = i + 1; j < n; ++j) {
            const double rj = cells[j]->phenotype.geometry.radius;
            const double cutoff = params.contact_radius_factor * (ri + rj);
            const double d = dist3(cells[i]->position, cells[j]->position);
            if (d <= cutoff) {
                gs.full_3d.push_back({ i, j });
                if (std::fabs(cells[i]->position[2] - cells[j]->position[2]) <= params.within_layer_dz_um) {
                    gs.within_layers.push_back({ i, j });
                }
            }
        }
    }

    // 2. Equal-edge cross-depth thinning control (same edge count as within_layers)
    gs.edge_matched = gs.full_3d;
    if (gs.edge_matched.size() > gs.within_layers.size()) {
        std::mt19937 rng(params.control_seed);
        std::shuffle(gs.edge_matched.begin(), gs.edge_matched.end(), rng);
        gs.edge_matched.resize(gs.within_layers.size());
        std::sort(gs.edge_matched.begin(), gs.edge_matched.end(),
            [](const Edge& u, const Edge& v) { return u.a != v.a ? u.a < v.a : u.b < v.b; });
    }

    // 3. Degree-preserving Maslov-Sneppen rewire of within_layers (preserves every cell's exact degree)
    gs.degree_preserving_rewire = maslov_sneppen_rewire(
        gs.within_layers,
        params.control_seed,
        params.rewire_swaps_per_edge
    );

    // 4. Uncoupled control (0 edges)
    gs.uncoupled.clear();
    return gs;
}

void select_seeds_and_core(
    const std::vector<PhysiCell::Cell*>& cells,
    const Parameters& params,
    std::vector<int>& out_seeds,
    std::vector<int>& out_core
) {
    out_seeds.clear();
    out_core.clear();
    const int n = static_cast<int>(cells.size());
    if (n == 0) return;

    // Centroid & maximum radius
    double cx = 0.0, cy = 0.0, cz = 0.0;
    for (int i = 0; i < n; ++i) {
        cx += cells[i]->position[0];
        cy += cells[i]->position[1];
        cz += cells[i]->position[2];
    }
    cx /= n; cy /= n; cz /= n;

    double r_max = 0.0;
    std::vector<double> radii_from_center(n, 0.0);
    for (int i = 0; i < n; ++i) {
        const double dx = cells[i]->position[0] - cx;
        const double dy = cells[i]->position[1] - cy;
        const double dz = cells[i]->position[2] - cz;
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        radii_from_center[i] = r;
        if (r > r_max) r_max = r;
    }

    // Core cells: r <= core_radius_fraction * R_max
    const double core_cutoff = params.core_radius_fraction * r_max;
    for (int i = 0; i < n; ++i) {
        if (radii_from_center[i] <= core_cutoff) {
            out_core.push_back(i);
        }
    }
    if (out_core.empty()) {
        int best = 0;
        for (int i = 1; i < n; ++i) {
            if (radii_from_center[i] < radii_from_center[best]) best = i;
        }
        out_core.push_back(best);
    }

    // Seed patch: top K cells along stimulus direction (-X side or +Z pole)
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    const bool is_pole_z = (params.stimulus_direction == "pole-plus-z");
    std::sort(order.begin(), order.end(), [&](int i, int j) {
        if (is_pole_z) {
            return cells[i]->position[2] > cells[j]->position[2]; // highest +Z
        }
        return cells[i]->position[0] < cells[j]->position[0];     // lowest -X
    });

    const int k = std::min(n, std::max(1, params.seed_count));
    out_seeds.assign(order.begin(), order.begin() + k);
    std::sort(out_seeds.begin(), out_seeds.end());
}

TraceResult solve_trace(
    const std::string& id,
    int n_cells,
    const std::vector<Edge>& edges,
    const std::vector<int>& seed_indices,
    const std::vector<int>& core_indices,
    const std::vector<double>& time_seconds,
    const Parameters& params
) {
    TraceResult res;
    res.id = id;
    res.edges = edges;
    const size_t n_frames = time_seconds.size();
    res.frames_mV.resize(n_frames);
    res.core_mean_delta_mV.resize(n_frames, 0.0);

    const double baseline_mV = (params.kinetics == Kinetics::CubicBistable)
                                   ? params.bistable_low_mV
                                   : params.rest_mV;
    std::vector<double> v(n_cells, baseline_mV);
    std::vector<char> is_seed(n_cells, 0);
    for (size_t i = 0; i < seed_indices.size(); ++i) {
        v[seed_indices[i]] = params.start_mV;
        is_seed[seed_indices[i]] = 1;
    }

    std::vector<char> crossed(n_cells, 0);
    std::vector<double> k1(n_cells), k2(n_cells), k3(n_cells), k4(n_cells), tmp(n_cells);

    auto record_frame = [&](size_t f) {
        res.frames_mV[f] = v;
        double sum_dv = 0.0;
        for (size_t c = 0; c < core_indices.size(); ++c) {
            sum_dv += (v[core_indices[c]] - baseline_mV);
        }
        const double mean_dv = core_indices.empty() ? 0.0 : (sum_dv / core_indices.size());
        res.core_mean_delta_mV[f] = mean_dv;
        if (mean_dv > res.peak_core_delta_mV) {
            res.peak_core_delta_mV = mean_dv;
            res.peak_time_s = time_seconds[f];
        }
        if (params.kinetics == Kinetics::CubicBistable) {
            for (int i = 0; i < n_cells; ++i) {
                if (!is_seed[i] && v[i] > params.bistable_thresh_mV) {
                    crossed[i] = 1;
                }
            }
        }
    };

    record_frame(0);

    for (size_t f = 1; f < n_frames; ++f) {
        const double dt_frame = time_seconds[f] - time_seconds[f - 1];
        const int substeps = std::max(1, static_cast<int>(std::ceil(dt_frame / params.max_rk4_dt_s)));
        const double h = dt_frame / substeps;

        for (int s = 0; s < substeps; ++s) {
            compute_rhs(v, edges, params, k1);
            for (int i = 0; i < n_cells; ++i) tmp[i] = v[i] + 0.5 * h * k1[i];
            compute_rhs(tmp, edges, params, k2);
            for (int i = 0; i < n_cells; ++i) tmp[i] = v[i] + 0.5 * h * k2[i];
            compute_rhs(tmp, edges, params, k3);
            for (int i = 0; i < n_cells; ++i) tmp[i] = v[i] + h * k3[i];
            compute_rhs(tmp, edges, params, k4);
            for (int i = 0; i < n_cells; ++i) {
                v[i] += (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
        }
        record_frame(f);
    }

    res.new_threshold_crossings = 0;
    for (int i = 0; i < n_cells; ++i) {
        if (crossed[i]) res.new_threshold_crossings++;
    }
    return res;
}

ExperimentResult run_topology_experiment(
    const std::vector<PhysiCell::Cell*>& cells,
    const Parameters& params
) {
    ExperimentResult exp;
    exp.params = params;
    const int n = static_cast<int>(cells.size());

    exp.cell_ids.resize(n);
    exp.cell_xyz.resize(n);
    exp.cell_radii.resize(n);
    exp.cell_types.resize(n);
    for (int i = 0; i < n; ++i) {
        exp.cell_ids[i] = cells[i]->ID;
        exp.cell_xyz[i] = cells[i]->position;
        exp.cell_radii[i] = cells[i]->phenotype.geometry.radius;
        exp.cell_types[i] = cells[i]->type;
    }

    select_seeds_and_core(cells, params, exp.seed_indices, exp.core_indices);
    GraphSet gs = build_contact_graphs(cells, params);

    const int nf = std::max(2, params.num_frames);
    exp.time_seconds.resize(nf);
    for (int f = 0; f < nf; ++f) {
        exp.time_seconds[f] = params.electrical_duration_s * static_cast<double>(f) / (nf - 1);
    }

    exp.full_3d = solve_trace("full_3d", n, gs.full_3d, exp.seed_indices, exp.core_indices, exp.time_seconds, params);
    exp.within_layers = solve_trace("within_layers", n, gs.within_layers, exp.seed_indices, exp.core_indices, exp.time_seconds, params);
    exp.edge_matched = solve_trace("edge_matched", n, gs.edge_matched, exp.seed_indices, exp.core_indices, exp.time_seconds, params);
    exp.degree_preserving_rewire = solve_trace("degree_preserving_rewire", n, gs.degree_preserving_rewire, exp.seed_indices, exp.core_indices, exp.time_seconds, params);
    exp.uncoupled = solve_trace("uncoupled", n, gs.uncoupled, exp.seed_indices, exp.core_indices, exp.time_seconds, params);
    return exp;
}

LiveStepSummary step_live_bioelectricity(
    const std::vector<PhysiCell::Cell*>& cells,
    const Parameters& params,
    double duration_s
) {
    LiveStepSummary summary;
    const int n = static_cast<int>(cells.size());
    summary.num_cells = n;
    if (n == 0 || duration_s <= 0.0) return summary;

    std::vector<double> v(n, params.rest_mV);
    std::vector<double> gj_scale(n, 1.0);
    std::vector<double> current_pA(n, 0.0);

    double sum_gj = 0.0;
    for (int i = 0; i < n; ++i) {
        PhysiCell::Cell* c = cells[i];
        const int v_idx = c->custom_data.find_variable_index("membrane_voltage_mV");
        if (v_idx >= 0) v[i] = c->custom_data[v_idx];
        const int g_idx = c->custom_data.find_variable_index("gj_conductance_scale");
        if (g_idx >= 0) gj_scale[i] = std::max(0.0, c->custom_data[g_idx]);
        const int i_idx = c->custom_data.find_variable_index("depolarizing_current_pA");
        if (i_idx >= 0) current_pA[i] = params.live_current_scale * c->custom_data[i_idx];
        // Dead cells decouple electrically and carry no active drive
        if (c->phenotype.death.dead) {
            gj_scale[i] = 0.0;
            current_pA[i] = 0.0;
        }
        sum_gj += gj_scale[i];
    }
    summary.mean_gj_scale = sum_gj / n;

    // Build live contact graph with symmetric hemichannel weights G_ij = G_0 * sqrt(s_i * s_j)
    // Respects params.live_topology ("full_3d", "within_layers", "edge_matched_3d", or "uncoupled")
    std::vector<Edge> edges;
    std::vector<double> edge_scale;
    std::vector<int> deg(n, 0);
    int heterotypic = 0;

    if (params.live_topology != "uncoupled" && params.coupling_S > 0.0) {
        const bool slab_only = (params.live_topology == "within_layers");
        const bool edge_matched = (params.live_topology == "edge_matched_3d");

        struct CandidateEdge {
            int a;
            int b;
            double w;
            uint64_t key;
        };
        std::vector<CandidateEdge> cands;
        size_t k_slab = 0;

        auto edge_hash = [&](int id_a, int id_b) -> uint64_t {
            uint64_t lo = static_cast<uint64_t>(std::min(id_a, id_b));
            uint64_t hi = static_cast<uint64_t>(std::max(id_a, id_b));
            uint64_t z = (hi << 32) ^ lo ^ (static_cast<uint64_t>(params.control_seed) * 0x9e3779b97f4a7c15ULL);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };

        for (int i = 0; i < n; ++i) {
            if (gj_scale[i] <= 0.0) continue;
            const double ri = cells[i]->phenotype.geometry.radius;
            for (int j = i + 1; j < n; ++j) {
                if (gj_scale[j] <= 0.0) continue;
                const bool in_slab = std::fabs(cells[i]->position[2] - cells[j]->position[2]) <= params.within_layer_dz_um;
                if (slab_only && !in_slab) continue;
                const double rj = cells[j]->phenotype.geometry.radius;
                const double cutoff = params.contact_radius_factor * (ri + rj);
                const double d = dist3(cells[i]->position, cells[j]->position);
                if (d <= cutoff) {
                    const double w = std::sqrt(gj_scale[i] * gj_scale[j]);
                    if (w > 0.0) {
                        if (edge_matched) {
                            if (in_slab) k_slab++;
                            cands.push_back({ i, j, w, edge_hash(cells[i]->ID, cells[j]->ID) });
                        } else {
                            edges.push_back({ i, j });
                            edge_scale.push_back(w);
                            deg[i]++;
                            deg[j]++;
                            if (cells[i]->type != cells[j]->type) heterotypic++;
                        }
                    }
                }
            }
        }

        if (edge_matched && !cands.empty() && k_slab > 0) {
            const size_t keep = std::min(k_slab, cands.size());
            if (keep < cands.size()) {
                std::nth_element(cands.begin(), cands.begin() + keep, cands.end(),
                    [](const CandidateEdge& u, const CandidateEdge& v) { return u.key < v.key; });
            }
            edges.reserve(keep);
            edge_scale.reserve(keep);
            for (size_t e = 0; e < keep; ++e) {
                const CandidateEdge& ce = cands[e];
                edges.push_back({ ce.a, ce.b });
                edge_scale.push_back(ce.w);
                deg[ce.a]++;
                deg[ce.b]++;
                if (cells[ce.a]->type != cells[ce.b]->type) heterotypic++;
            }
        }
    }
    summary.num_edges = static_cast<int>(edges.size());
    summary.heterotypic_edges = heterotypic;

    // Sub-stepped RK4 integration
    const int substeps = std::max(1, static_cast<int>(std::ceil(duration_s / params.max_rk4_dt_s)));
    const double h = duration_s / substeps;
    std::vector<double> k1(n), k2(n), k3(n), k4(n), tmp(n);

    for (int s = 0; s < substeps; ++s) {
        compute_rhs_weighted(v, edges, edge_scale, current_pA, params, k1);
        for (int i = 0; i < n; ++i) tmp[i] = v[i] + 0.5 * h * k1[i];
        compute_rhs_weighted(tmp, edges, edge_scale, current_pA, params, k2);
        for (int i = 0; i < n; ++i) tmp[i] = v[i] + 0.5 * h * k2[i];
        compute_rhs_weighted(tmp, edges, edge_scale, current_pA, params, k3);
        for (int i = 0; i < n; ++i) tmp[i] = v[i] + h * k3[i];
        compute_rhs_weighted(tmp, edges, edge_scale, current_pA, params, k4);
        for (int i = 0; i < n; ++i) {
            v[i] += (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
    }

    // Write voltages, non-negative depolarization_mV (for PhysiCell Hill grammar rules), and degree
    double sum_v = 0.0;
    double sum_depol = 0.0;
    double max_depol = 0.0;
    for (int i = 0; i < n; ++i) {
        PhysiCell::Cell* c = cells[i];
        const double depol = std::max(0.0, v[i] - params.rest_mV);
        const int v_idx = c->custom_data.find_variable_index("membrane_voltage_mV");
        if (v_idx >= 0) c->custom_data[v_idx] = v[i];
        const int dp_idx = c->custom_data.find_variable_index("depolarization_mV");
        if (dp_idx >= 0) c->custom_data[dp_idx] = depol;
        const int d_idx = c->custom_data.find_variable_index("electrical_degree");
        if (d_idx >= 0) c->custom_data[d_idx] = static_cast<double>(deg[i]);

        sum_v += v[i];
        sum_depol += depol;
        if (depol > max_depol) max_depol = depol;
    }

    summary.mean_voltage_mV = sum_v / n;
    summary.mean_depolarization_mV = sum_depol / n;
    summary.max_depolarization_mV = max_depol;
    return summary;
}

void write_to_cell_custom_data(
    const std::vector<PhysiCell::Cell*>& cells,
    const TraceResult& trace,
    const std::vector<int>& seed_indices,
    int frame_index,
    double rest_mV
) {
    if (cells.empty() || trace.frames_mV.empty()) return;
    const int n = static_cast<int>(cells.size());
    const int fi = std::max(0, std::min(frame_index, static_cast<int>(trace.frames_mV.size()) - 1));

    std::vector<int> deg(n, 0);
    for (size_t e = 0; e < trace.edges.size(); ++e) {
        deg[trace.edges[e].a]++;
        deg[trace.edges[e].b]++;
    }
    std::vector<char> is_seed(n, 0);
    for (size_t i = 0; i < seed_indices.size(); ++i) is_seed[seed_indices[i]] = 1;

    for (int i = 0; i < n; ++i) {
        PhysiCell::Cell* c = cells[i];
        const double vi = trace.frames_mV[fi][i];
        const int v_idx = c->custom_data.find_variable_index("membrane_voltage_mV");
        if (v_idx >= 0) c->custom_data[v_idx] = vi;
        const int dp_idx = c->custom_data.find_variable_index("depolarization_mV");
        if (dp_idx >= 0) c->custom_data[dp_idx] = std::max(0.0, vi - rest_mV);
        const int d_idx = c->custom_data.find_variable_index("electrical_degree");
        if (d_idx >= 0) c->custom_data[d_idx] = static_cast<double>(deg[i]);
        const int s_idx = c->custom_data.find_variable_index("is_voltage_seed");
        if (s_idx >= 0) c->custom_data[s_idx] = is_seed[i] ? 1.0 : 0.0;
    }
}

bool export_replay_json(
    const ExperimentResult& exp,
    const std::string& filepath
) {
    std::ofstream out(filepath.c_str());
    if (!out.is_open()) return false;

    const Parameters& p = exp.params;
    const bool is_bistable = (p.kinetics == Kinetics::CubicBistable);

    std::vector<char> is_seed(exp.cell_ids.size(), 0);
    for (size_t i = 0; i < exp.seed_indices.size(); ++i) is_seed[exp.seed_indices[i]] = 1;
    std::vector<char> is_core(exp.cell_ids.size(), 0);
    for (size_t i = 0; i < exp.core_indices.size(); ++i) is_core[exp.core_indices[i]] = 1;

    out << "{\n";
    out << "  \"schema\": \"physivolt-spheroid-replay/0.1.0\",\n";
    out << "  \"bistable\": " << (is_bistable ? "true" : "false") << ",\n";
    out << "  \"model\": {\n";
    out << "    \"kinetics\": \"" << (is_bistable ? "cubic-bistable" : "passive-rc") << "\",\n";
    out << std::setprecision(12);
    out << "    \"restMv\": " << p.rest_mV << ",\n";
    out << "    \"startMv\": " << p.start_mV << ",\n";
    out << "    \"capacitanceF\": " << p.capacitance_F << ",\n";
    out << "    \"leakS\": " << p.leak_S << ",\n";
    out << "    \"coupledS\": " << p.coupling_S << ",\n";
    out << "    \"couplingS\": " << p.coupling_S << ",\n";
    out << "    \"contactFactor\": " << p.contact_radius_factor << ",\n";
    out << "    \"stepSeconds\": " << p.max_rk4_dt_s << ",\n";
    out << "    \"stimulusDirection\": \"" << p.stimulus_direction << "\",\n";
    out << "    \"withinLayerDzUm\": " << p.within_layer_dz_um << ",\n";
    out << "    \"controlSeed\": " << p.control_seed << "\n";
    out << "  },\n";

    // Top-level seeded array (exact key consumed by anatomical-compiler/generate_bistable.py)
    out << "  \"seeded\": [";
    for (size_t i = 0; i < exp.seed_indices.size(); ++i) {
        if (i) out << ",";
        out << exp.seed_indices[i];
    }
    out << "],\n";

    // timeSeconds
    out << "  \"timeSeconds\": [";
    out << std::fixed << std::setprecision(6);
    for (size_t i = 0; i < exp.time_seconds.size(); ++i) {
        if (i) out << ",";
        out << exp.time_seconds[i];
    }
    out << "],\n";

    // cells (exact integer PhysiCell IDs)
    out << "  \"cells\": [";
    for (size_t i = 0; i < exp.cell_ids.size(); ++i) {
        if (i) out << ",";
        out << "{\"id\":" << exp.cell_ids[i]
            << ",\"xyz\":[" << exp.cell_xyz[i][0] << "," << exp.cell_xyz[i][1] << "," << exp.cell_xyz[i][2] << "]"
            << ",\"radius\":" << exp.cell_radii[i]
            << ",\"type\":" << exp.cell_types[i]
            << ",\"isSeed\":" << (is_seed[i] ? "true" : "false")
            << ",\"isCore\":" << (is_core[i] ? "true" : "false") << "}";
    }
    out << "],\n";

    // Full 3D edges, onMv, offMv (Format A consumed directly by delphisci/scripts/spheroid/check-replay.mjs)
    out << "  \"edges\": ";
    write_edge_array(out, exp.full_3d.edges);
    out << ",\n";
    out << "  \"onMv\": ";
    write_frames_array(out, exp.full_3d.frames_mV);
    out << ",\n";
    out << "  \"offMv\": ";
    write_frames_array(out, exp.uncoupled.frames_mV);
    out << ",\n";

    // Topology comparison controls
    out << "  \"topology\": {\n";
    out << "    \"depthAxis\": \"Z\",\n";
    out << "    \"layerToleranceUm\": " << p.within_layer_dz_um << ",\n";
    out << "    \"coreRadiusFraction\": " << p.core_radius_fraction << ",\n";
    out << "    \"coreIndices\": [";
    for (size_t i = 0; i < exp.core_indices.size(); ++i) {
        if (i) out << ",";
        out << exp.core_indices[i];
    }
    out << "],\n";
    out << "    \"seedIndices\": [";
    for (size_t i = 0; i < exp.seed_indices.size(); ++i) {
        if (i) out << ",";
        out << exp.seed_indices[i];
    }
    out << "],\n";
    out << "    \"summary\": {\n";
    out << "      \"full3dPeakCoreMv\": " << exp.full_3d.peak_core_delta_mV << ",\n";
    out << "      \"withinLayersPeakCoreMv\": " << exp.within_layers.peak_core_delta_mV << ",\n";
    out << "      \"edgeMatchedPeakCoreMv\": " << exp.edge_matched.peak_core_delta_mV << ",\n";
    out << "      \"degreePreservingRewirePeakCoreMv\": " << exp.degree_preserving_rewire.peak_core_delta_mV << ",\n";
    out << "      \"uncoupledPeakCoreMv\": " << exp.uncoupled.peak_core_delta_mV << "\n";
    out << "    },\n";
    out << "    \"layerLimited\": {\"edges\": ";
    write_edge_array(out, exp.within_layers.edges);
    out << ", \"voltageMv\": ";
    write_frames_array(out, exp.within_layers.frames_mV);
    out << "},\n";
    out << "    \"edgeMatched\": {\"seed\": " << p.control_seed << ", \"edges\": ";
    write_edge_array(out, exp.edge_matched.edges);
    out << ", \"voltageMv\": ";
    write_frames_array(out, exp.edge_matched.frames_mV);
    out << "},\n";
    out << "    \"degreePreservingRewire\": {\"seed\": " << p.control_seed << ", \"edges\": ";
    write_edge_array(out, exp.degree_preserving_rewire.edges);
    out << ", \"voltageMv\": ";
    write_frames_array(out, exp.degree_preserving_rewire.frames_mV);
    out << "}\n";
    out << "  }\n";
    out << "}\n";

    out.close();
    return true;
}

} // namespace PhysiVolt
