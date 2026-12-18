## AR-2.31

**Escape stops a long process**

Escape now stops Abracadabra, the Accuracy cleaning, the batch, loading many wave fronts, the movie of wave fronts and the average of wave front files. The step that is running (one interferogram, the stand removal) ends first; the status bar says "Escape: stopping after the current step". Abracadabra then says it was stopped: the wave fronts made so far stay in the list and a folder renamed already keeps its new name, so the next Abracadabra goes on with it. Escape in a question that comes up meanwhile only closes the question.

**Abracadabra Directions: a direction taken while it works is processed next**

With Directions on, after each direction saved Abracadabra looks at the mirror folder again: a direction of the record renamed by hand and not processed yet (`187-45` without `45.wft`) is worked first, else a new date folder (the oldest first) is renamed to the next direction and worked. It goes on until no new folder is left or the record is finished. While pictures still come into the folder it waits until no file has changed for 30 s ("Waiting for … pictures still coming in"). A plain number folder (`188`) stays a record of its own.
