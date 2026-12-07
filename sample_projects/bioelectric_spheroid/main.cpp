#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>

#include "./core/PhysiCell.h"
#include "./modules/PhysiCell_standard_modules.h"
#include "./addons/PhysiVolt/PhysiVolt.h"
#include "./custom_modules/custom.h"

using namespace BioFVM;
using namespace PhysiCell;

int main( int argc, char* argv[] )
{
    bool XML_status = false;
    char copy_command[1024];
    if (argc > 1) {
        XML_status = load_PhysiCell_config_file(argv[1]);
        std::snprintf(copy_command, sizeof(copy_command), "cp %s %s", argv[1], PhysiCell_settings.folder.c_str());
    } else {
        XML_status = load_PhysiCell_config_file("./config/PhysiCell_settings.xml");
        std::snprintf(copy_command, sizeof(copy_command), "cp ./config/PhysiCell_settings.xml %s", PhysiCell_settings.folder.c_str());
    }
    if (!XML_status) { exit(-1); }

    system(copy_command);
    omp_set_num_threads(PhysiCell_settings.omp_num_threads);

    setup_microenvironment();
    double mechanics_voxel_size = 30.0;
    create_cell_container_for_microenvironment(microenvironment, mechanics_voxel_size);

    create_cell_types();
    setup_tissue();

    // Configure PhysiVolt parameters from XML <user_parameters>
    PhysiVolt::Parameters vp;
    const std::string kin = parameters.strings("physivolt_kinetics");
    vp.kinetics = (kin == "cubic_bistable") ? PhysiVolt::Kinetics::CubicBistable : PhysiVolt::Kinetics::PassiveRC;
    vp.stimulus_direction = parameters.strings("physivolt_stimulus_direction");
    vp.seed_count = parameters.ints("physivolt_seed_count");
    vp.rest_mV = parameters.doubles("physivolt_rest_mV");
    vp.start_mV = parameters.doubles("physivolt_start_mV");
    vp.coupling_S = parameters.doubles("physivolt_coupling_S");
    vp.control_seed = static_cast<uint32_t>(parameters.ints("physivolt_control_seed"));
    vp.electrical_duration_s = parameters.doubles("physivolt_duration_s");
    vp.num_frames = parameters.ints("physivolt_num_frames");

    std::cout << "\n[PhysiVolt] Running 5-topology bioelectric comparison ("
              << (vp.kinetics == PhysiVolt::Kinetics::PassiveRC ? "passive_rc" : "cubic_bistable")
              << ", stimulus=" << vp.stimulus_direction
              << ", seeds=" << vp.seed_count << ")...\n";

    PhysiVolt::ExperimentResult exp = PhysiVolt::run_topology_experiment(*all_cells, vp);

    auto print_row = [](const char* name, const PhysiVolt::TraceResult& tr) {
        std::cout << "  " << std::left << std::setw(26) << name
                  << " edges=" << std::setw(6) << tr.edges.size()
                  << " peak_core_dV=" << std::fixed << std::setprecision(4) << tr.peak_core_delta_mV << " mV"
                  << " @ " << std::setprecision(1) << (tr.peak_time_s * 1000.0) << " ms"
                  << std::endl;
    };
    print_row("Full 3D graph", exp.full_3d);
    print_row("Within layers only", exp.within_layers);
    print_row("Edge-matched control", exp.edge_matched);
    print_row("Degree-preserving rewire", exp.degree_preserving_rewire);
    print_row("Coupling off (control)", exp.uncoupled);

    // Export LeanBio / DELPHI-compatible JSON replay
    const std::string replay_path = PhysiCell_settings.folder + "/bioelectric_replay.json";
    if (PhysiVolt::export_replay_json(exp, replay_path)) {
        std::cout << "[PhysiVolt] Wrote replay JSON: " << replay_path << std::endl;
    } else {
        std::cerr << "[PhysiVolt] ERROR: Failed to write " << replay_path << std::endl;
        return 1;
    }

    // Write peak within-layers frame into Cell::custom_data and save standard PhysiCell SVG + MultiCellDS
    int peak_frame = 0;
    double best_dv = -1.0;
    for (size_t f = 0; f < exp.within_layers.core_mean_delta_mV.size(); ++f) {
        if (exp.within_layers.core_mean_delta_mV[f] > best_dv) {
            best_dv = exp.within_layers.core_mean_delta_mV[f];
            peak_frame = static_cast<int>(f);
        }
    }
    PhysiVolt::write_to_cell_custom_data(*all_cells, exp.within_layers, exp.seed_indices, peak_frame);

    set_save_biofvm_mesh_as_matlab(true);
    set_save_biofvm_data_as_matlab(true);
    set_save_biofvm_cell_data(true);
    set_save_biofvm_cell_data_as_custom_matlab(true);

    char filename[1024];
    std::snprintf(filename, sizeof(filename), "%s/final", PhysiCell_settings.folder.c_str());
    save_PhysiCell_to_MultiCellDS_v2(filename, microenvironment, PhysiCell_globals.current_time);

    PhysiCell_SVG_options.length_bar = 100;
    std::snprintf(filename, sizeof(filename), "%s/final_voltage_z0.svg", PhysiCell_settings.folder.c_str());
    SVG_plot(filename, microenvironment, 0.0, PhysiCell_globals.current_time, voltage_coloring_function, paint_by_density_percentage);

    std::cout << "[PhysiVolt] Saved MultiCellDS + voltage SVG snapshot in " << PhysiCell_settings.folder << "/\n";
    return 0;
}
