This code goal is to develop a simple microscopic scaled simulation based on the Lennard-Jones potential

# Input 
A file containing cartesian coordinates of a particle system.
The format is the following : 
> 0    1 
> type x y z
> type x y z

First line is the number of input types
Type is ignored here

# Computation

The current implementation isnt definitive and is based on the 
formula we were given.

### Lennard Jones Energy :
$$ 
U^{LJ} = 4 * \sum_{i=1}^N \sum_{i=1}^N \epsilon^* [(\frac{r^*}{r_{ij}})^12]
- 2[(\frac{r^*}{r_{ij}})^6] = 4 * \sum_{i=1}^N \sum_{j>1}^N u_{ij}
$$

Forces computations  :
Periodic conditions  :
Angular momentum : 
Velocity Verlet :
Berendsen thermostat :

# Output 

Total potential energy of the simulation
Sum of the forces on each axis
Total sum of the forces
Total cinetic energy
Total sum of the energies
Temerature of the system

# Optimization in the compoutation : 

Cut off radius for Lennard Jones
Wrap around method (PBC) instead of explicit translations
Multiple time step for velocity verlet algorithm

# Code optimization ideas :

Temporary table for neighbors (cut off radius)

# Usefull ressources : 

https://fortranwiki.org/fortran/show/Keywords
https://fortran-lang.org/en/learn/
https://en.wikipedia.org/wiki/Lennard-Jones_potential
https://en.wikipedia.org/wiki/Periodic_boundary_conditions
https://en.wikipedia.org/wiki/Verlet_integration
