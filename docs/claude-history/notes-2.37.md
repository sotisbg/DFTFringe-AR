## AR-2.37

**Abracadabra Directions: the noise in the report is always worked out with the spherical term (Z8)**

The noise for the "Accuracy / reliability" section was worked out without Z8, as the directions were, so a report made with "Enable All" always said in red that the RMS settings had changed, and the noise figures did not belong to the RMS beside them. The noise is now worked out with the Zernike terms that are checked when Abracadabra is started, and always with Z8.

**The directions follow the Z8 check box**

The directions, the average with the stand removed and the record 0N are made with Z8 when it is checked at the start of Abracadabra, and without it when it is not. Before they were always without it. Uncheck Z8 first to see the sessions without the spherical error.

The red line in the report stays and now means a real difference: the terms, the smoothing or the wavefront are not those the noise was worked out for. Records saved with an older version keep their old noise figures; run Test Stand Astig Removal again on their directions to renew them.
