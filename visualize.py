#!/usr/bin/env python3

# importing mplot3d toolkits
from mpl_toolkits import mplot3d
import numpy as np
import matplotlib.pyplot as plt


def parse_data(filename):
    positions = []
    with open(filename, 'r') as file:
        lines = file.readlines()
        
        for line in lines[1:]:
            parts = line.split()
            if(len(parts) != 4):
                print("Error : Invalid line while parsing file -> Skipping")
                continue
            x,y,z = map(float, parts[1:4])
            positions.append((x,y,z))
    return positions


filename = "particule.xyz"
parsed_position = parse_data(filename)

x = [pos[0] for pos in parsed_position]
y = [pos[1] for pos in parsed_position]
z = [pos[2] for pos in parsed_position]

fig = plt.figure()

# syntax for 3-D projection
ax = plt.axes(projection ='3d')

# defining axes
#c = x + y
ax.scatter(x, y, z) # c = c)

ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
# syntax for plotting
ax.set_title('3d plot of molecules position')
plt.savefig("Initial_state.pdf", format='pdf')
