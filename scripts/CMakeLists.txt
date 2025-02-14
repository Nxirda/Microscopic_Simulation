#Scripts targets defined here to keep the thing modular

add_custom_target(plot
    COMMAND gnuplot -c ${CMAKE_CURRENT_SOURCE_DIR}/plot.gpi ${CMAKE_CURRENT_SOURCE_DIR}/../files/result.csv
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Generating plots using Gnuplot"
)

add_custom_target(vmd
    #COMMAND vmd -e ${CMAKE_CURRENT_SOURCE_DIR}/visualize.tcl ${CMAKE_CURRENT_SOURCE_DIR}/../files/result.pdb
    message(STATUS "${CMAKE_CURRENT_SOURCE_DIR}/visualize.tcl ${CMAKE_CURRENT_SOURCE_DIR}/../files/result.pdb")
    #WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    #COMMENT "Running VMD visualization"
)
