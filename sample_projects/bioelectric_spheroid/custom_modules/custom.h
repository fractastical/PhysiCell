#ifndef __bioelectric_spheroid_custom_h__
#define __bioelectric_spheroid_custom_h__

#include "../core/PhysiCell.h"
#include "../modules/PhysiCell_standard_modules.h"

using namespace BioFVM;
using namespace PhysiCell;

void create_cell_types( void );
void setup_microenvironment( void );
void setup_tissue( void );

std::vector<std::string> voltage_coloring_function( Cell* pCell );

#endif
