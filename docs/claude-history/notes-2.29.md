## AR-2.29

**Abracadabra Directions: more cases handled**

- **The next direction always goes on after the last one.** A missing angle is not filled: with 0, 45, 90 and 180 the new date folder becomes 225. The first direction of a record is the one after the widest gap round the circle, so a record that goes past 360 (270, 315, 0, 90) continues correctly (135).
- **A direction folder started by hand** (for example 4-135 next to 4-0 … 4-90, without a date folder) is processed after one question instead of stopping with "a record has 4 or 8 directions". With 5–7 directions the record stays open. With exactly 4 the question has three buttons: Yes — finish the record with 4 directions; No — process only, 4 more follow; Cancel.
- **A record with 8 directions and a date folder next to it:** instead of a message, a question whether to finish the record first (its unprocessed directions, the stand, 0N). The date folder is left for the next Abracadabra.
- **Several date folders at once:** with Directions on, the unprocessed directions of the open record come first, then all date folders in the order they were created, after one question that shows the new names. Wave fronts already made from a folder go with it.
- **A record is finished** only when its 0N.wft is there, every direction has its `<angle>.wft` and none of them is newer. A folder renamed by hand to direction 0 (4 → 4-0) is processed, and its old 04.wft/.zrn/.jpg are replaced by the record of the directions without a question.
- **Folders like 4-0-2** (a direction taken again by hand) are ignored: they are not a date folder, not a direction and are never renamed.

Without Directions a date folder is always the next record, as before.
