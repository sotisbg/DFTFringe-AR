## AR-2.28

**Abracadabra finishes a record when there is no new date folder**

Before, Abracadabra stopped with "There is no folder with today's date" when the mirror folder held only numbered folders. Now it looks at the newest record:

- **A record taken in directions** (N-0, N-45 … 4 or 8 folders) without its `0N.wft`, with Directions on or off: after one question that lists the directions already averaged and the ones still to process, only the directions without their `<angle>.wft` are processed. The ones with it are used as they are. Then the stand is removed and `AverageStandRemoved.wft`, `0N stand.pdf` and `0N.wft/.zrn/.jpg` are saved. Another number of direction folders, or a folder with neither interferograms nor `<angle>.wft`, gives a message instead.
- **A record in one folder that is already renamed** (for example `12` without `012.wft`) is processed in place, as if it had been opened.

At the end of a record taken in directions, the list now keeps the previous record, this record (`0N.wft`) and their difference, next to the average with the stand removed and the stand.

Fixed: the pictures of the records (`01.jpg` next to `01.wft` in the mirror folder) were counted as interferograms, so starting from the mirror folder could take it for a folder of interferograms.
