This code goal is to develop a simple microscopic simulation based on the Lennard-Jones potential

# Input 
A file containing cartesian coordinates of a particle system.
The format is the following : 
> 0    1   
> type x y z  
> type x y z  

First line is the number of input types
Type is ignored here

When the input is parsed we need to be checking for duplicates particles
as it's physically wrong to have two particles at the same place

---

# Computation

The current implementation isnt definitive and is based on the 
formula we were given.

Lennard Jones Energy  
Forces computations  
Periodic conditions  
Angular momentum  
Velocity Verlet  
Berendsen thermostat  

Everything is detailed in the "Equations" pdf linked to the project  

---  

# Output 

PDB formatted file with the smiulation state at different time steps,
for now informations are dumped every ten iterations

---

# Optimization in the compoutation : 

Cut off radius for Lennard Jones
Wrap around method (PBC) instead of explicit translations
Multiple time step for velocity verlet algorithm

---

# Code optimization ideas :

Temporary table for neighbors (cut off radius)

--- 

# Usefull ressources : 

https://fortranwiki.org/fortran/show/Keywords  
https://fortran-lang.org/en/learn/  
https://en.wikipedia.org/wiki/Lennard-Jones_potential  
https://en.wikipedia.org/wiki/Periodic_boundary_conditions  
https://en.wikipedia.org/wiki/Verlet_integration
https://www.biostat.jhsph.edu/~iruczins/teaching/260.655/links/pdbformat.pdf
