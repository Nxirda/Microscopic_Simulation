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

We have the Lennard Jones formula : 

```f90
for i=1, N
    for j = i+1, N
        U_ij
    end for
end fo
```

1                   2
pow_r_12/r_12 - pow_r_6/r_6

forces : 1 * (pow_r_2/r_2) - 2 * (pow_r_2/r_2)
