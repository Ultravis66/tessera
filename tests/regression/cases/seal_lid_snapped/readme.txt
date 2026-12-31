A cup with a lid 0.8 mm above its rim, snapped, cells of 2 mm that may not get finer.

Why it is here: With the gap sealed the inside of the cup is cut off from the flow and must not be meshed.
Must pass checkMesh with 0 damaged wall faces, and the log lists the sealed gap ("Sealed gaps: ...").
The surface was written by a small script that is not in the repository.

Seen with the shape check (December 2026): the log had no "Sealed gaps" line for this case, the inside of the cup was left out,
and nothing said so. The walls here have no entry of their own, only "defaultType wall" says what they are. That was lost
when the surface was split at its sharp edges, and a patch that is no wall has no gaps to look for. The walls stay walls
now: the gap is listed as sealed. Without "maxLevels 0" the mesher makes the cells finer there by itself and the gap stays open.
A gap that is closed all the same gets the warning REVIEW(shape), and the user decides whether it may stay closed (29 December 2026).
