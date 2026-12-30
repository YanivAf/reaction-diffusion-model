# Brusselator lab

## Problem

The original BASIC lab for Dynamic Complex Systems Analysis no longer runs. The later Python animation shows only a heatmap of X and does not restore the lab's outcome.

## Flow

A person chooses A, B, rates, diffusion, and setup flags, then reads the A-B stability map and the diagnosis. Setup stays fully visible. The map axes stay fixed while those values change, so the plot does not jump. Reset restores the default values. Parameters, Trajectory, and Grid are navigation buttons. Moving to Trajectory or Grid accepts the current parameters. If kinetics is on, they watch the homogeneous trajectory and can restart it. They then run the 2D grid, inspect cells, restart the grid, save the state, or return to parameters. Clicking a cell on the X grid makes the X concentration editable, and clicking a cell on the Y grid makes the Y concentration editable, so a local disturbance can be introduced for pattern formation.

Default A=1.5, B=4.1, all rates 1, Dx=1, Dy=4, torus on. That default is temporally and spatially unstable, so the intended demo is oscillation plus pattern formation.

Zero A, B, or any rate switches to diffusion only. Kinetics and diffusion both off is rejected.
