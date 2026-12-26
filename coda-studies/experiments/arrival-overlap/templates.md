# Does an overlap assemble a familiar or repeated rhythm?

Final exploratory test after the top-tenth count (56/441). Previous timing
and spacing scores are known. This narrower hypothesis allows irregular
patterns. Keep exactly the primary 441 pairs and their admissible relative
placements, including 369 cases with a next marked wearer coda.

**Familiar shape.** Combine the two sets of click times, in time order.
Normalize the first and last to zero and one, preserving all internal times.
Ask how close the inner points are to a nonoverlapping coda with that same
click count, in mean absolute normalized time. Use the nearest example.
The library uses all retained codas of either role that have no positive
time overlap with any other retained call in their view. Build each
library solely from development (training) dates, leaving out the query
date whenever applicable. Require five library examples per count.
Keep all views of a date together. These are isolated annotations and
could still include unmarked sounds, split calls or merged rows.

**Repetition.** Does the same joint rhythm anticipate the next B coda?
Allow a different click count. Compare the normalized shapes interpolated
on 101 evenly spaced fractions of click index from first to last. Mean
absolute discrepancy in normalized time is lower for more similar shapes.
Check exact agreement in click count separately. Compare against both
single parts and all permitted displacements. Apply this to B's known
later starts only, never infer that no other calls occurred.

For each, compare actual distance to mean distance across the same shifts
as the original gap test (including zero). Average within date then across
dates. Require at least 5% lower distance than shifted alignments on all
three panels, positive under date deletion, at least 20 matches on 4/4/2
dates and for repetition also beat copying either component. Raw accuracy
across click counts depends on ordinary repertoire and on interpolation.
Recount the selected counts and distances independently using a different
implementation. The broad possibility of joint meaning predicts neither
exact midpoints nor a recognizable single-voice pattern by necessity.
