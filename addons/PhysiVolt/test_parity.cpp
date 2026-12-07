/*
###############################################################################
# PhysiVolt Parity Test Harness                                               #
#                                                                             #
# Compares PhysiVolt::solve_trace (C++11 sub-stepped RK4) cell-by-cell and    #
# frame-by-frame against an external reference fixture (e.g.                  #
# MesmerPrism/anatomical-compiler data/fixed-replay.json generated via        #
# scipy.sparse.linalg.expm_multiply).                                         #
#                                                                             #
# Build:                                                                      #
#   g++ -O3 -std=c++11 -fopenmp -I. addons/PhysiVolt/test_parity.cpp \        #
#       addons/PhysiVolt/PhysiVolt.cpp core/PhysiCell_custom.cpp \            #
#       -o physivolt_parity                                                   #
# Run:                                                                        #
#   ./physivolt_parity <fixture.txt> [max_err_tolerance_mV]                   #
###############################################################################
*/

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "./PhysiVolt.h"

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <fixture.txt> [tolerance_mV=0.001]\n";
        return 2;
    }
    const std::string fixture_path = argv[1];
    const double tol_mV = (argc >= 3) ? std::atof(argv[2]) : 0.001;

    std::ifstream in(fixture_path.c_str());
    if (!in.is_open()) {
        std::cerr << "Failed to open fixture: " << fixture_path << "\n";
        return 2;
    }

    int n = 0, nt = 0, ns = 0, nc = 0;
    in >> n >> nt >> ns >> nc;
    std::vector<double> times(nt);
    for (int i = 0; i < nt; ++i) in >> times[i];
    std::vector<int> seeds(ns), core(nc);
    for (int i = 0; i < ns; ++i) in >> seeds[i];
    for (int i = 0; i < nc; ++i) in >> core[i];

    PhysiVolt::Parameters p;
    p.kinetics = PhysiVolt::Kinetics::PassiveRC;
    p.rest_mV = -70.0;
    p.start_mV = -38.0;
    p.capacitance_F = 1e-11;
    p.leak_S = 2e-11;
    p.coupling_S = 7.5e-10;
    p.max_rk4_dt_s = 0.00025;

    std::string tag, name;
    int ne = 0, nf = 0;
    bool all_pass = true;
    int traces_checked = 0;

    while (in >> tag >> name >> ne >> nf) {
        std::vector<PhysiVolt::Edge> edges(ne);
        for (int e = 0; e < ne; ++e) in >> edges[e].a >> edges[e].b;
        std::vector<std::vector<double> > ref(nf, std::vector<double>(n));
        for (int f = 0; f < nf; ++f) {
            for (int i = 0; i < n; ++i) in >> ref[f][i];
        }

        PhysiVolt::TraceResult got = PhysiVolt::solve_trace(name, n, edges, seeds, core, times, p);
        double max_abs_err = 0.0;
        double ref_peak_core = 0.0;
        for (int f = 0; f < nf; ++f) {
            double csum = 0.0;
            for (size_t k = 0; k < core.size(); ++k) csum += (ref[f][core[k]] - p.rest_mV);
            const double cmean = core.empty() ? 0.0 : (csum / core.size());
            if (cmean > ref_peak_core) ref_peak_core = cmean;
            for (int i = 0; i < n; ++i) {
                const double err = std::fabs(got.frames_mV[f][i] - ref[f][i]);
                if (err > max_abs_err) max_abs_err = err;
            }
        }
        const bool ok = (max_abs_err <= tol_mV);
        if (!ok) all_pass = false;
        traces_checked++;

        std::cout << (ok ? "[PASS] " : "[FAIL] ")
                  << std::left << std::setw(16) << name
                  << " edges=" << std::setw(5) << ne
                  << " ref_peak=" << std::fixed << std::setprecision(6) << ref_peak_core
                  << " cpp_peak=" << got.peak_core_delta_mV
                  << " peak_diff=" << std::scientific << std::setprecision(3)
                  << std::fabs(got.peak_core_delta_mV - ref_peak_core)
                  << " max_cell_frame_err_mV=" << max_abs_err << "\n";
    }

    if (traces_checked == 0) {
        std::cerr << "No traces parsed from fixture.\n";
        return 2;
    }
    return all_pass ? 0 : 1;
}
