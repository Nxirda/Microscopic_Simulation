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
-> with Verlet lists
Berendsen thermostat  

Everything is detailed in the "Equations" pdf linked to the project  

Algorithm scheme : 

Compute the mean error for one point (= value representing the mean term after 
the cut off radius)

Build neighbor list for each point
Compute velocity verlet to make the simulation go forward
velocity verlet depends on lennard jones term and is divided
in two parts : one where we compute weak interactions and the other
the strong ones

---  

# Output 

PDB formatted file with the smiulation state at different time steps,
for now informations are dumped every ten iterations

---

# Optimization in the computation : 

Cut off radius for Lennard Jones
Wrap around method (PBC) instead of explicit translations
Multiple time step for velocity verlet algorithm

---

# Code optimization ideas :
P5(x) term : care that we need to get r_cut = r_max and not r_cut now 

Temporary table for neighbors (cut off radius)

Optuna to improve the dr parameter

Maybe sort the particles also
->  and use lennard jones only on the particles that are 
    inferior to R_cut

Nearest neighbor efficiently

Store the data in contiguous manner for the lists

Note that i might have miss understood the error term and 
it s actually the interactions that are constant in the LJ term

--- 

# Usefull ressources : 

https://fortranwiki.org/fortran/show/Keywords  
https://fortran-lang.org/en/learn/  
https://en.wikipedia.org/wiki/Lennard-Jones_potential  
https://en.wikipedia.org/wiki/Periodic_boundary_conditions  
https://en.wikipedia.org/wiki/Verlet_integration  
https://www.biostat.jhsph.edu/~iruczins/teaching/260.655/links/pdbformat.pdf  
https://curc.readthedocs.io/en/latest/programming/OpenMP-Fortran.html 

# Questions : 

Do we need to periodically correct the mass center ? And how ?
Do we need to recalibrate the temperature in VV ? (That s just berendsen)
Do we need to add the delta_U ?                   (Ja)
Do we need to then fix all the verlet lists ?     (Ja)

LJ shall be ~ -2000

In the end at m steps we recalibrate the whole system
