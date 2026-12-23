## AR-2.35

**Stand wizard: the "spots fixed to the camera" filter is removed**

The filter added in AR-2.23 took the tilt of a rotation for spots along the edge of the mirror and replaced whole arcs at 0.91 - 0.97 of the radius. The average with the stand removed got a jagged step of 0.03 - 0.05 wave there, up on one side of the mirror and down on the other, seen in the Foucault and Ronchi simulations. It was in the saved wavefront, not in the simulation.

The average of the rotations is a plain average again, as before AR-2.23. The reflection of the laser stays in it as faint spots, one per rotation: each is 4 or 8 times weaker than in a single direction.

Averages saved with AR-2.23 - AR-2.34 keep the step. To get rid of it, run the stand wizard again on the wavefronts of the directions.
