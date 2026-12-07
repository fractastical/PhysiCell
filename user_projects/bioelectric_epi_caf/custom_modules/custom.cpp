#include "./custom.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

void create_cell_types( void )
{
    if (parameters.ints.find_index("random_seed") != -1) {
        SeedRandom(parameters.ints("random_seed"));
    }

    initialize_default_cell_definition();
    cell_defaults.phenotype.secretion.sync_to_microenvironment(&microenvironment);
    cell_defaults.functions.volume_update_function = standard_volume_update_function;
    cell_defaults.functions.update_velocity = standard_update_cell_velocity;
    cell_defaults.functions.update_migration_bias = NULL;
    cell_defaults.functions.update_phenotype = NULL;
    cell_defaults.functions.custom_cell_rule = NULL;
    cell_defaults.functions.contact_function = NULL;
    cell_defaults.functions.add_cell_basement_membrane_interactions = NULL;
    cell_defaults.functions.calculate_distance_to_membrane = NULL;

    initialize_cell_definitions_from_pugixml();
    build_cell_definitions_maps();
    setup_signal_behavior_dictionaries();
    setup_cell_rules();

    // Optional BB94 MMP-inhibition control (Mehta et al. 2025 Figs 3-4): zero ECM degradation
    if (parameters.bools("bb94_mmp_inhibition")) {
        int ecm_idx = microenvironment.find_density_index("ecm");
        if (ecm_idx >= 0) {
            for (size_t k = 0; k < cell_definitions_by_index.size(); ++k) {
                cell_definitions_by_index[k]->phenotype.secretion.uptake_rates[ecm_idx] = 0.0;
            }
            std::cout << "[bioelectric_epi_caf] BB94 MMP inhibition active: ECM uptake_rate set to 0.\n";
        }
    }

    display_cell_definitions(std::cout);
}

void setup_microenvironment( void )
{
    initialize_microenvironment();
}

namespace {

void place_hcp_spheroid(
    double cx, double cy, double cz,
    double radius_um,
    Cell_Definition* primary_cd,
    Cell_Definition* mixed_cd,
    double mixed_fraction
) {
    const double cell_r = primary_cd->phenotype.geometry.radius;
    const double spacing = 2.0 * cell_r;
    const double dy = spacing * std::sqrt(3.0) * 0.5;
    const double dz = spacing * std::sqrt(2.0 / 3.0);

    const int nz = static_cast<int>(std::ceil(radius_um / dz)) + 1;
    const int ny = static_cast<int>(std::ceil(radius_um / dy)) + 1;
    const int nx = static_cast<int>(std::ceil(radius_um / spacing)) + 1;

    int count = 0;
    for (int kz = -nz; kz <= nz; ++kz) {
        const double z = kz * dz;
        const double z_off_x = (std::abs(kz) % 2 == 1) ? (0.5 * spacing) : 0.0;
        const double z_off_y = (std::abs(kz) % 2 == 1) ? (spacing / (2.0 * std::sqrt(3.0))) : 0.0;
        for (int ky = -ny; ky <= ny; ++ky) {
            const double y = ky * dy + z_off_y;
            const double y_off_x = (std::abs(ky) % 2 == 1) ? (0.5 * spacing) : 0.0;
            for (int kx = -nx; kx <= nx; ++kx) {
                const double x = kx * spacing + y_off_x + z_off_x;
                if (x * x + y * y + z * z <= radius_um * radius_um) {
                    Cell_Definition* chosen = primary_cd;
                    if (mixed_cd != NULL && UniformRandom() < mixed_fraction) {
                        chosen = mixed_cd;
                    }
                    Cell* pC = create_cell(*chosen);
                    pC->assign_position(cx + x, cy + y, cz + z);
                    count++;
                }
            }
        }
    }
    std::cout << "[bioelectric_epi_caf] Placed " << count << " cells at ("
              << cx << ", " << cy << ", " << cz << "), R=" << radius_um << " um\n";
}

} // namespace

void setup_tissue( void )
{
    Cell_Definition* epi = find_cell_definition("epithelial_tumor");
    Cell_Definition* caf = find_cell_definition("fibroblast");
    const double R = parameters.doubles("spheroid_radius_um");
    const std::string mode = parameters.strings("geometry_mode");

    if (mode == "separated_spheroids") {
        const double gap = parameters.doubles("inter_spheroid_gap_um");
        const double half_sep = R + 0.5 * gap;
        std::cout << "[bioelectric_epi_caf] Geometry: separated_spheroids (MCF7 at -x, CAF at +x, gap="
                  << gap << " um)\n";
        place_hcp_spheroid(-half_sep, 0.0, 0.0, R, epi, NULL, 0.0);
        place_hcp_spheroid(+half_sep, 0.0, 0.0, R, caf, NULL, 0.0);
    } else {
        std::cout << "[bioelectric_epi_caf] Geometry: heterospheroid (1:1 mixed MCF7 + CAF)\n";
        place_hcp_spheroid(0.0, 0.0, 0.0, R, epi, caf, 0.5);
    }
}

std::vector<std::string> bioelectric_epi_caf_coloring( Cell* pCell )
{
    std::vector<std::string> out = { "rgb(60,110,180)", "black", "rgb(180,210,240)", "black" };
    if (pCell->phenotype.death.dead) {
        return { "rgb(140,140,140)", "black", "rgb(90,90,90)", "black" };
    }

    const int dp_idx = pCell->custom_data.find_variable_index("depolarization_mV");
    const double depol = (dp_idx >= 0) ? pCell->custom_data[dp_idx] : 0.0;
    const double t = std::max(0.0, std::min(1.0, depol / 25.0));

    char buf[64];
    if (pCell->type_name == "fibroblast") {
        // Green-to-gold CAF coloration modulated by depolarization
        int r = static_cast<int>(std::round(40 + 185 * t));
        int g = static_cast<int>(std::round(165 + 40 * t));
        int b = static_cast<int>(std::round(90 - 50 * t));
        std::snprintf(buf, sizeof(buf), "rgb(%d,%d,%d)", r, g, b);
    } else if (pCell->type_name == "mesenchymal_tumor") {
        // Magenta/orange invasive mesenchymal tumor cells
        int r = static_cast<int>(std::round(210 + 40 * t));
        int g = static_cast<int>(std::round(70 + 70 * t));
        int b = static_cast<int>(std::round(130 - 90 * t));
        std::snprintf(buf, sizeof(buf), "rgb(%d,%d,%d)", r, g, b);
    } else {
        // Blue (polarized) -> warm red/amber (depolarized) epithelial tumor cells
        int r = static_cast<int>(std::round(45 + 200 * t));
        int g = static_cast<int>(std::round(105 + 40 * (1.0 - std::fabs(2.0 * t - 1.0))));
        int b = static_cast<int>(std::round(205 - 165 * t));
        std::snprintf(buf, sizeof(buf), "rgb(%d,%d,%d)", r, g, b);
    }
    out[0] = buf;
    out[2] = buf;
    return out;
}
