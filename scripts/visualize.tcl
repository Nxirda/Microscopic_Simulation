mol new [lindex $argv 0] waitfor all

mol representation Licorice 0.3 10.0
mol addrep top

display projection orthographic

animate update reset
animate forward
