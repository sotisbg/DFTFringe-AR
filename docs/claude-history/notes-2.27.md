## AR-2.27

**Abracadabra Directions: directions taken in advance**

With Directions on, Abracadabra finds the direction folders of the open record that were taken and renamed but not processed yet (for example 168-0, 168-45, 168-90 with interferograms and without their `<angle>.wft`). After one question it processes them one by one, in direction order from the first angle. A new date folder next to them, if there is one, comes last as the next direction. Between the directions the wave fronts of the previous one leave the list; its average is saved in its `<angle>.wft`. If one direction stops, the rest are not processed.

The record now ends by the directions that are processed (the folders with their `<angle>.wft`): after 4 Abracadabra asks whether 4 more follow (not when the folder of the 5th is there already), after 8 it removes the stand and saves the record.
