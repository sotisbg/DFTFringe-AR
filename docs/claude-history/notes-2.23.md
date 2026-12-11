## AR-2.23

**Spots fixed to the camera are removed in the stand wizard**

The reflection of the laser (or dust on the optics) stays at one place of the camera. After the rotations are turned back it lands on a different place of the mirror in every rotation, so it showed up 4 or 8 times in the average. The stand wizard (and Abracadabra Directions) now compares every rotation with the others: where only one of them stands out as a small spot, the average takes the other rotations there. Real features of the mirror are in all rotations and stay. Needs 3 or more rotations. The stand PDF lists what was removed under "Spots fixed to the camera". On AR2629 (4 rotations) the spots fell from 0.10 to 0.025 wave, the level of the noise elsewhere.

**Star test: inside and outside focus on one scale**

Each defocused image was cropped on its own (to a point in the faint halo), so the two discs were shown on different scales and their sizes could not be compared. Both are now shown on one fixed scale, set by 10 waves of defocus: the disc grows with the waves as in the eyepiece, 7 waves (the default) is 70 % of the 10 wave disc. Above 10 waves the scale follows the defocus. The defocus film uses the largest defocus of the film. A difference in size inside / outside focus that remains is the mirror's (e.g. secondary spherical aberration, Z16).

**Foucault: 70% zone button**

The change in 2.14 had the two sources the wrong way round. With a moving source the knife now goes to sag/2, with a fixed source to sag (sag = r²/2R) - the 70 % zone in both cases.

**Wave front files remember annular Zernikes and the edge mask**

A .wft now stores whether annular Zernikes were used (and the size of the hole) and the edge mask. When it is loaded and the configuration differs, the program asks whether to make the configuration match, as it does for the diameter and ROC. Before, after an annular mirror a full one was analysed with annular Zernikes without a word. An older file with no center hole, loaded while annular Zernikes are on, asks whether to turn them off. Older versions skip the new lines.

**Smooth current wavefront / Edit Zernike**

Each keeps its own Max order: Smooth 22 by default, Edit Zernike 12 by default. They shared one setting and changed each other.
