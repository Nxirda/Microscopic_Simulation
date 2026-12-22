# Microscopic Simulation

![Standard](https://img.shields.io/badge/standard-Fortran%202018-blue.svg?logo=fortran)
[![License](https://img.shields.io/badge/license-BSD%203-blue.svg)](https://opensource.org/licenses/BSD-3-Clause)

A small molecular dynamics simulation based on the Lennard-Jones potential,
written in Fortran 2018 and parallelized with OpenMP.

- Lennard-Jones interactions with a smooth cutoff
- Periodic boundary conditions
- Sorted Verlet (neighbor) lists
- Velocity-Verlet integration
- Berendsen thermostat

## Build

Requirements: gfortran (the only supported compiler), OpenMP, CMake 3.16 or
newer, and Ninja.

```shell
cmake -S . -B Build -G Ninja
cd Build
ninja
```

The default build type is `Release`. For a build with warnings and no
optimization, add `-DCMAKE_BUILD_TYPE=Debug`.

## Run

```shell
ninja run
```

To pass options, run the executable **from the build directory**, because the
default file paths are relative to it:

```shell
./Simulation.exe -s 1000 -f 20
```

| Option | Description | Default |
|---|---|---|
| `-i`, `--input_file` | Input file | `../files/particule.xyz` |
| `-pf`, `--pdb_file` | Output PDB file | `../files/result.pdb` |
| `-cf`, `--csv_file` | Output CSV file | `../files/result.csv` |
| `-n`, `--nb_particles` | Number of particles to use | all in the file |
| `-s`, `--simulation_steps` | Number of steps to run | 300 |
| `-r`, `--recalibration_steps` | Steps between two recalibrations | 20 |
| `-f`, `--output_frequency` | Steps between two outputs | 10 |
| `-v`, `--verbose` | Print the run settings | off |
| `-h`, `--help` | Print the help | |

A recalibration applies the thermostat, folds the particles back into the box
and rebuilds the Verlet lists.

Physical constants (box size, cutoff, time step, temperature...) are set at
compile time in `src/Constants.f90`.

### Other targets

Each one needs the matching tool installed.

| Target | Description | Tool |
|---|---|---|
| `ninja plot` | Plot the CSV columns to PDF files in the build directory | gnuplot |
| `ninja vmd` | Open the PDB output | VMD |
| `ninja doc` | Generate the documentation | Doxygen |
| `ninja fmt` | Format the sources | fprettify |

### Check the results

Initial momenta are random, so two runs never give identical results. This
script checks physical invariants instead (zero total momentum and net force,
energies and temperature in range):

```shell
python3 ../scripts/check_physics.py ../files/result.csv
```

## Input

One header line, then one particle per line:

```text
0 1
type x y z
type x y z
```

The type is ignored. Two particles must not share the same position: it is
physically wrong and the forces would diverge.

## Output

Both files are written every `-f` steps.

- **PDB**: particle positions, one model per output step.
- **CSV**: `Step,SumForces,SumMomentum,U_LJ,U_K,SumEnergy,T`

## Model

### Lennard-Jones potential

For two particles at distance $r$:

```math
u(r) = 4 \epsilon \left[ \left( \frac{\sigma}{r} \right)^{12}
     - 2 \left( \frac{\sigma}{r} \right)^{6} \right]
```

The factor 2 puts the minimum of the potential at $r = \sigma$.

The total energy counts each pair once. For periodic conditions, $j$ also runs
over the 27 copies of the box (the box itself and its 26 neighbors):

```math
U^{LJ} = \sum_{i=1}^{N} \sum_{\substack{j > i \\ r_{ij} < r_{max}}}
         \left[ u(r_{ij}) + 4 \epsilon \, \delta U \right] P_5(r_{ij})
```

$\delta U$ is a constant that accounts for the particles beyond the cutoff,
with $\rho$ the particle density:

```math
\delta U = 16 \pi \rho \epsilon
           \left( \frac{1}{9 r_{max}^{9}} - \frac{2}{3 r_{max}^{3}} \right)
```

### Smooth cutoff

$P_5$ brings the potential smoothly to zero between $r_{min} = R_c - \delta_r$
and $r_{max} = R_c + \delta_r$, which keeps it continuous and differentiable.
With $t = (r - r_{min}) / (r_{max} - r_{min})$:

```math
P_5(r) =
\begin{cases}
    1                               & r \leq r_{min} \\
    1 - 10 t^3 + 15 t^4 - 6 t^5     & r_{min} < r < r_{max} \\
    0                               & r \geq r_{max}
\end{cases}
```

```math
\frac{d P_5}{d r} = \frac{-30 t^2 + 60 t^3 - 30 t^4}{r_{max} - r_{min}},
\qquad r_{min} < r < r_{max}
```

### Forces

The force on a particle is $\vec{F}_i = - \vec{\nabla}_i U^{LJ}$. Without the
smooth cutoff, the gradient for one pair is:

```math
\frac{\partial u}{\partial x_i} =
    -48 \epsilon
    \left[ \left( \frac{\sigma}{r_{ij}} \right)^{12}
         - \left( \frac{\sigma}{r_{ij}} \right)^{6} \right]
    \frac{x_i - x_j}{r_{ij}^2}
```

### Velocity-Verlet

With $\vec{p}_i$ the momentum of particle $i$, each step computes:

```math
\begin{aligned}
    \vec{p}_i \left( t + \tfrac{\Delta t}{2} \right) &=
        \vec{p}_i(t) - \tfrac{\Delta t}{2} \vec{\nabla}_i U(t) \\
    \vec{r}_i (t + \Delta t) &=
        \vec{r}_i(t) + \frac{\Delta t}{m_i} \vec{p}_i \left( t + \tfrac{\Delta t}{2} \right) \\
    \vec{p}_i (t + \Delta t) &=
        \vec{p}_i \left( t + \tfrac{\Delta t}{2} \right)
        - \tfrac{\Delta t}{2} \vec{\nabla}_i U(t + \Delta t)
\end{aligned}
```

### Berendsen thermostat

The temperature is driven towards $T_0$:

```math
\frac{dT}{dt} = \frac{T_0 - T}{\tau}
```

In practice, each recalibration rescales the momenta with a coupling constant
$\gamma$:

```math
\vec{p}_i \leftarrow \vec{p}_i \left[ 1 + \gamma \left( \frac{T_0}{T} - 1 \right) \right]
```

## Resources

- [Fortran keywords](https://fortranwiki.org/fortran/show/Keywords) and
  [Fortran tutorials](https://fortran-lang.org/en/learn/)
- [OpenMP with Fortran](https://curc.readthedocs.io/en/latest/programming/OpenMP-Fortran.html)
- [Lennard-Jones potential](https://en.wikipedia.org/wiki/Lennard-Jones_potential)
- [Periodic boundary conditions](https://en.wikipedia.org/wiki/Periodic_boundary_conditions)
- [Verlet integration](https://en.wikipedia.org/wiki/Verlet_integration)
- [PDB format](https://www.biostat.jhsph.edu/~iruczins/teaching/260.655/links/pdbformat.pdf)

## License

[BSD 3-Clause](LICENSE)
