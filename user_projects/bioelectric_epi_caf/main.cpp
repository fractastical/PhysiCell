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

    // Configure PhysiVolt parameters from XML
    PhysiVolt::Parameters vp;
    vp.kinetics = PhysiVolt::Kinetics::PassiveRC;
    vp.rest_mV = parameters.doubles("physivolt_rest_mV");
    vp.start_mV = parameters.doubles("physivolt_start_mV");
    vp.coupling_S = parameters.doubles("physivolt_coupling_S");
    vp.seed_count = parameters.ints("physivolt_seed_count");
    vp.control_seed = static_cast<uint32_t>(parameters.ints("physivolt_control_seed"));
    vp.within_layer_dz_um = parameters.doubles("physivolt_within_layer_dz_um");
    const double live_step_s = parameters.doubles("physivolt_live_step_s");

    set_save_biofvm_mesh_as_matlab(true);
    set_save_biofvm_data_as_matlab(true);
    set_save_biofvm_cell_data(true);
    set_save_biofvm_cell_data_as_custom_matlab(true);

    // Initial bioelectric solve + snapshot
    PhysiVolt::LiveStepSummary init_elec = PhysiVolt::step_live_bioelectricity(*all_cells, vp, live_step_s);
    std::cout << "\n[PhysiVolt+Grammar] t=0 min: cells=" << init_elec.num_cells
              << " edges=" << init_elec.num_edges
              << " heterotypic_edges=" << init_elec.heterotypic_edges
              << " mean_depol=" << std::fixed << std::setprecision(2) << init_elec.mean_depolarization_mV << " mV\n";

    char filename[1024];
    std::snprintf(filename, sizeof(filename), "%s/initial", PhysiCell_settings.folder.c_str());
    save_PhysiCell_to_MultiCellDS_v2(filename, microenvironment, PhysiCell_globals.current_time);
    PhysiCell_SVG_options.length_bar = 100;
    std::snprintf(filename, sizeof(filename), "%s/initial.svg", PhysiCell_settings.folder.c_str());
    SVG_plot(filename, microenvironment, 0.0, PhysiCell_globals.current_time, bioelectric_epi_caf_coloring, paint_by_density_percentage);

    double next_elec_time = phenotype_dt;
    double report_time = 180.0;

    try {
        while (PhysiCell_globals.current_time < PhysiCell_settings.max_time + 0.1 * diffusion_dt) {
            if (std::fabs(PhysiCell_globals.current_time - PhysiCell_globals.next_full_save_time) < 0.01 * diffusion_dt) {
                std::snprintf(filename, sizeof(filename), "%s/output%08u",
                              PhysiCell_settings.folder.c_str(), PhysiCell_globals.full_output_index);
                save_PhysiCell_to_MultiCellDS_v2(filename, microenvironment, PhysiCell_globals.current_time);
                PhysiCell_globals.full_output_index++;
                PhysiCell_globals.next_full_save_time += PhysiCell_settings.full_save_interval;
            }
            if (std::fabs(PhysiCell_globals.current_time - PhysiCell_globals.next_SVG_save_time) < 0.01 * diffusion_dt) {
                std::snprintf(filename, sizeof(filename), "%s/snapshot%08u.svg",
                              PhysiCell_settings.folder.c_str(), PhysiCell_globals.SVG_output_index);
                SVG_plot(filename, microenvironment, 0.0, PhysiCell_globals.current_time,
                         bioelectric_epi_caf_coloring, paint_by_density_percentage);
                PhysiCell_globals.SVG_output_index++;
                PhysiCell_globals.next_SVG_save_time += PhysiCell_settings.SVG_save_interval;
            }

            // Advance diffusion + cell phenotypes (including cell_rules.csv!) + mechanics
            microenvironment.simulate_diffusion_decay(diffusion_dt);
            ((Cell_Container*)microenvironment.agent_container)->update_all_cells(
                PhysiCell_globals.current_time, phenotype_dt, mechanics_dt, diffusion_dt
            );
            PhysiCell_globals.current_time += diffusion_dt;

            // Update PhysiVolt gap-junction voltage network on every phenotype interval
            if (PhysiCell_globals.current_time >= next_elec_time - 0.01 * diffusion_dt) {
                PhysiVolt::LiveStepSummary elec = PhysiVolt::step_live_bioelectricity(*all_cells, vp, live_step_s);
                next_elec_time += phenotype_dt;

                if (PhysiCell_globals.current_time >= report_time - 0.01 * diffusion_dt) {
                    int n_epi = 0, n_mes = 0, n_caf = 0;
                    for (size_t i = 0; i < all_cells->size(); ++i) {
                        const std::string& tn = (*all_cells)[i]->type_name;
                        if (tn == "epithelial_tumor") n_epi++;
                        else if (tn == "mesenchymal_tumor") n_mes++;
                        else if (tn == "fibroblast") n_caf++;
                    }
                    std::cout << "[PhysiVolt+Grammar] t=" << std::setw(5) << std::fixed << std::setprecision(0)
                              << PhysiCell_globals.current_time << " min: "
                              << "epi=" << n_epi << " mes=" << n_mes << " caf=" << n_caf
                              << " | edges=" << elec.num_edges << " (het=" << elec.heterotypic_edges << ")"
                              << " | mean_depol=" << std::setprecision(2) << elec.mean_depolarization_mV
                              << " mV (max=" << elec.max_depolarization_mV << " mV)"
                              << " | mean_gj=" << elec.mean_gj_scale << "\n";
                    report_time += 180.0;
                }
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }

    // Export final MultiCellDS + SVG
    std::snprintf(filename, sizeof(filename), "%s/final", PhysiCell_settings.folder.c_str());
    save_PhysiCell_to_MultiCellDS_v2(filename, microenvironment, PhysiCell_globals.current_time);
    std::snprintf(filename, sizeof(filename), "%s/final.svg", PhysiCell_settings.folder.c_str());
    SVG_plot(filename, microenvironment, 0.0, PhysiCell_globals.current_time, bioelectric_epi_caf_coloring, paint_by_density_percentage);

    // Run Lean-verifiable 5-topology PassiveRC replay audit on the evolved 3D tissue geometry
    std::cout << "\n[PhysiVolt] Exporting Lean-verifiable 5-topology replay on evolved tissue ("
              << all_cells->size() << " cells)...\n";
    PhysiVolt::ExperimentResult exp = PhysiVolt::run_topology_experiment(*all_cells, vp);
    const std::string replay_path = PhysiCell_settings.folder + "/bioelectric_replay.json";
    PhysiVolt::export_replay_json(exp, replay_path);
    std::cout << "[PhysiVolt] Wrote replay JSON: " << replay_path
              << " (full_3d peak_core_dV=" << std::setprecision(4) << exp.full_3d.peak_core_delta_mV
              << " mV, within_layers=" << exp.within_layers.peak_core_delta_mV
              << " mV, rewired=" << exp.degree_preserving_rewire.peak_core_delta_mV << " mV)\n";

    return 0;
}
