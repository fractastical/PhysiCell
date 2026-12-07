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

    display_cell_definitions(std::cout);
}

void setup_microenvironment( void )
{
    initialize_microenvironment();
}

void setup_tissue( void )
{
    Cell_Definition* tumor_cd = find_cell_definition("tumor");
    const double R = parameters.doubles("spheroid_radius_um");
    const double cell_r = tumor_cd->phenotype.geometry.radius;
    const double spacing = 2.0 * cell_r;
    const double dy = spacing * std::sqrt(3.0) * 0.5;
    const double dz = spacing * std::sqrt(2.0 / 3.0);

    const int nz = static_cast<int>(std::ceil(R / dz)) + 1;
    const int ny = static_cast<int>(std::ceil(R / dy)) + 1;
    const int nx = static_cast<int>(std::ceil(R / spacing)) + 1;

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
                if (x * x + y * y + z * z <= R * R) {
                    Cell* pC = create_cell(*tumor_cd);
                    pC->assign_position(x, y, z);
                    count++;
                }
            }
        }
    }
    std::cout << "[bioelectric_hypoxia] Placed " << count << " 3D tumor spheroid cells (R=" << R << " um)\n";
}

std::vector<std::string> bioelectric_hypoxia_coloring( Cell* pCell )
{
    std::vector<std::string> out = { "rgb(60,110,180)", "black", "rgb(180,210,240)", "black" };
    if (pCell->phenotype.death.dead) {
        return { "rgb(140,140,140)", "black", "rgb(90,90,90)", "black" };
    }

    const int dp_idx = pCell->custom_data.find_variable_index("depolarization_mV");
    const double depol = (dp_idx >= 0) ? pCell->custom_data[dp_idx] : 0.0;
    const double t = std::max(0.0, std::min(1.0, depol / 25.0));

    char buf[64];
    if (pCell->type_name == "motile tumor") {
        // Warm orange/magenta motile invasive tumor cells
        int r = static_cast<int>(std::round(220 + 35 * t));
        int g = static_cast<int>(std::round(95 + 85 * t));
        int b = static_cast<int>(std::round(40 + 40 * (1.0 - t)));
        std::snprintf(buf, sizeof(buf), "rgb(%d,%d,%d)", r, g, b);
    } else {
        // Deep blue (polarized) -> crimson/gold (depolarized) tumor cells
        int r = static_cast<int>(std::round(40 + 205 * t));
        int g = static_cast<int>(std::round(95 + 45 * (1.0 - std::fabs(2.0 * t - 1.0))));
        int b = static_cast<int>(std::round(205 - 165 * t));
        std::snprintf(buf, sizeof(buf), "rgb(%d,%d,%d)", r, g, b);
    }
    out[0] = buf;
    out[2] = buf;
    return out;
}
