#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <vector>

#include "./core/PhysiCell.h"
#include "./modules/PhysiCell_standard_modules.h"
#include "./addons/PhysiVolt/PhysiVolt.h"
#include "./custom_modules/custom.h"

using namespace BioFVM;
using namespace PhysiCell;

namespace {

double percentile_sorted(const std::vector<double>& sorted, double p) {
    if (sorted.empty()) return 0.0;
    const double idx = p * static_cast<double>(sorted.size() - 1);
    const size_t lo = static_cast<size_t>(std::floor(idx));
    const size_t hi = std::min(sorted.size() - 1, lo + 1);
    const double frac = idx - static_cast<double>(lo);
    return sorted[lo] * (1.0 - frac) + sorted[hi] * frac;
}

void log_spread_row(
    std::ofstream& csv,
    double time_min,
    const std::vector<Cell*>& cells,
    const PhysiVolt::LiveStepSummary& elec,
    double init_radius_um
) {
    int n_epi = 0, n_mes = 0, n_caf = 0;
    std::vector<double> r_tumor, r_xy_tumor, z_tumor;
    double sum_depol_core = 0.0, sum_depol_rim = 0.0;
    int n_core = 0, n_rim = 0;

    for (size_t i = 0; i < cells.size(); ++i) {
        Cell* c = cells[i];
        if (c->phenotype.death.dead) continue;
        const double x = c->position[0], y = c->position[1], z = c->position[2];
        const double r = std::sqrt(x * x + y * y + z * z);
        const int dp_idx = c->custom_data.find_variable_index("depolarization_mV");
        const double depol = (dp_idx >= 0) ? c->custom_data[dp_idx] : 0.0;

        if (c->type_name == "epithelial_tumor") {
            n_epi++;
            r_tumor.push_back(r);
            r_xy_tumor.push_back(std::sqrt(x * x + y * y));
            z_tumor.push_back(std::fabs(z));
        } else if (c->type_name == "mesenchymal_tumor") {
            n_mes++;
            r_tumor.push_back(r);
            r_xy_tumor.push_back(std::sqrt(x * x + y * y));
            z_tumor.push_back(std::fabs(z));
        } else if (c->type_name == "fibroblast") {
            n_caf++;
        }

        if (r <= 0.5 * init_radius_um) {
            sum_depol_core += depol;
            n_core++;
        } else if (r >= 0.75 * init_radius_um) {
            sum_depol_rim += depol;
            n_rim++;
        }
    }

    std::sort(r_tumor.begin(), r_tumor.end());
    std::sort(r_xy_tumor.begin(), r_xy_tumor.end());
    std::sort(z_tumor.begin(), z_tumor.end());

    const double r50 = percentile_sorted(r_tumor, 0.50);
    const double r95 = percentile_sorted(r_tumor, 0.95);
    const double rmax = r_tumor.empty() ? 0.0 : r_tumor.back();
    const double r95_xy = percentile_sorted(r_xy_tumor, 0.95);
    const double z95 = percentile_sorted(z_tumor, 0.95);
    const double mean_core = n_core > 0 ? (sum_depol_core / n_core) : 0.0;
    const double mean_rim = n_rim > 0 ? (sum_depol_rim / n_rim) : 0.0;

    csv << std::fixed << std::setprecision(3)
        << time_min << "," << cells.size() << "," << (n_epi + n_mes) << ","
        << n_epi << "," << n_mes << "," << n_caf << ","
        << r50 << "," << r95 << "," << rmax << ","
        << r95_xy << "," << z95 << ","
        << elec.mean_depolarization_mV << "," << mean_core << "," << mean_rim << ","
        << elec.num_edges << "," << elec.heterotypic_edges << "\n";
}

} // namespace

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
    if (parameters.strings.find_index("physivolt_live_topology") != -1) {
        vp.live_topology = parameters.strings("physivolt_live_topology");
    }
    if (parameters.doubles.find_index("physivolt_live_current_scale") != -1) {
        vp.live_current_scale = parameters.doubles("physivolt_live_current_scale");
    }
    const double live_step_s = parameters.doubles("physivolt_live_step_s");
    const double init_radius_um = parameters.doubles("spheroid_radius_um");

    set_save_biofvm_mesh_as_matlab(true);
    set_save_biofvm_data_as_matlab(true);
    set_save_biofvm_cell_data(true);
    set_save_biofvm_cell_data_as_custom_matlab(true);

    // Initial bioelectric solve + snapshot + spread metrics CSV
    PhysiVolt::LiveStepSummary init_elec = PhysiVolt::step_live_bioelectricity(*all_cells, vp, live_step_s);
    std::ofstream spread_csv((PhysiCell_settings.folder + "/spread_metrics.csv").c_str());
    spread_csv << "time_min,n_total,n_tumor,n_epi,n_mes,n_caf,r50_um,r95_um,rmax_um,r95_xy_um,z95_um,mean_depol_mV,core_depol_mV,rim_depol_mV,edges,het_edges\n";
    log_spread_row(spread_csv, 0.0, *all_cells, init_elec, init_radius_um);
    std::cout << "\n[PhysiVolt+Grammar] t=0 min (topo=" << vp.live_topology
              << ", I_scale=" << vp.live_current_scale << "): cells=" << init_elec.num_cells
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
    double next_csv_time = 60.0;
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

                if (PhysiCell_globals.current_time >= next_csv_time - 0.01 * diffusion_dt) {
                    log_spread_row(spread_csv, PhysiCell_globals.current_time, *all_cells, elec, init_radius_um);
                    spread_csv.flush();
                    next_csv_time += 60.0;
                }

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
    bool skip_replay = false;
    if (parameters.bools.find_index("skip_final_replay") != -1) {
        skip_replay = parameters.bools("skip_final_replay");
    }
    if (!skip_replay) {
        std::cout << "\n[PhysiVolt] Exporting Lean-verifiable 5-topology replay on evolved tissue ("
                  << all_cells->size() << " cells)...\n";
        PhysiVolt::ExperimentResult exp = PhysiVolt::run_topology_experiment(*all_cells, vp);
        const std::string replay_path = PhysiCell_settings.folder + "/bioelectric_replay.json";
        PhysiVolt::export_replay_json(exp, replay_path);
        std::cout << "[PhysiVolt] Wrote replay JSON: " << replay_path
                  << " (full_3d peak_core_dV=" << std::setprecision(4) << exp.full_3d.peak_core_delta_mV
                  << " mV, within_layers=" << exp.within_layers.peak_core_delta_mV
                  << " mV, rewired=" << exp.degree_preserving_rewire.peak_core_delta_mV << " mV)\n";
    }

    return 0;
}
