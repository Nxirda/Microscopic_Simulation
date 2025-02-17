#Scripts targets defined here to keep the thing modular

add_custom_target(plot
    COMMAND gnuplot -c ${CMAKE_CURRENT_SOURCE_DIR}/plot.gpi ${CMAKE_CURRENT_SOURCE_DIR}/../files/result.csv
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Generating plots using Gnuplot"
)

set(PDB_PATH ${CMAKE_CURRENT_SOURCE_DIR}/../files/result.pdb)
add_custom_target(vmd
    COMMAND vmd -e ${CMAKE_CURRENT_SOURCE_DIR}/visualize.tcl ${PDB_PATH}
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Running VMD visualization"
)
