#include "./custom.h"

#include <cmath>
#include <cstdio>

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
    display_cell_definitions(std::cout);
}

void setup_microenvironment( void )
{
    initialize_microenvironment();
}

// Build a 3D HCP-layered tumor spheroid matching PhysiCell's default cancer-immune radius (~8.41 um/cell).
void setup_tissue( void )
{
    Cell_Definition* pTumor = find_cell_definition("tumor_cell");
    if (!pTumor) pTumor = &cell_defaults;

    const double R_spheroid = parameters.doubles("spheroid_radius_um");
    const double cell_r = pTumor->phenotype.geometry.radius;
    const double spacing = 0.95 * 2.0 * cell_r; // ~16.0 um center-to-center
    const double row_dy = spacing * std::sqrt(3.0) * 0.5;
    const double layer_dz = spacing * std::sqrt(2.0 / 3.0);

    const int nz = static_cast<int>(std::ceil(R_spheroid / layer_dz));
    const int ny = static_cast<int>(std::ceil(R_spheroid / row_dy)) + 1;
    const int nx = static_cast<int>(std::ceil(R_spheroid / spacing)) + 1;

    int count = 0;
    for (int iz = -nz; iz <= nz; ++iz) {
        const double z = iz * layer_dz;
        const bool odd_z = ((iz & 1) != 0);
        for (int iy = -ny; iy <= ny; ++iy) {
            const double y = iy * row_dy + (odd_z ? (row_dy / 3.0) : 0.0);
            const bool odd_y = ((iy & 1) != 0);
            for (int ix = -nx; ix <= nx; ++ix) {
                const double x = ix * spacing + (odd_y ? (0.5 * spacing) : 0.0) + (odd_z ? (0.5 * spacing) : 0.0);
                if (x * x + y * y + z * z <= R_spheroid * R_spheroid) {
                    Cell* pC = create_cell(*pTumor);
                    pC->assign_position(x, y, z);
                    pC->is_movable = false; // fixed spheroid lattice for exact topology comparison
                    count++;
                }
            }
        }
    }
    std::cout << "[bioelectric_spheroid] Created 3D HCP tumor spheroid with "
              << count << " cells (R = " << R_spheroid << " um, cell_r = " << cell_r << " um)."
              << std::endl;
}

std::vector<std::string> voltage_coloring_function( Cell* pCell )
{
    std::vector<std::string> output(4, "rgb(34,52,92)");
    const int v_idx = pCell->custom_data.find_variable_index("membrane_voltage_mV");
    const double v = (v_idx >= 0) ? pCell->custom_data[v_idx] : -70.0;
    const double dv = std::max(0.0, v - (-70.0));
    const double t = std::min(1.0, std::log1p(dv * 1.45) / std::log1p(32.0 * 1.45));

    const int r = static_cast<int>(34 + t * (246 - 34));
    const int g = static_cast<int>(52 + t * (208 - 52));
    const int b = static_cast<int>(92 + (1.0 - t) * 86);
    char buf[64];
    std::snprintf(buf, sizeof(buf), "rgb(%d,%d,%d)", r, g, b);
    output[0] = buf;
    output[1] = "rgb(20,32,53)";
    output[2] = buf;
    output[3] = "rgb(20,32,53)";
    return output;
}
