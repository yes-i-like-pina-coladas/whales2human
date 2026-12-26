# Additional tests after the first results

Exploratory follow-up fixed after f1e97a8. The gain for openings without
movement was +0.796 on later S19A and +0.360 for May (one date negative).
Mean centring excess on 325/49/67 overlaps was +.0146/+.0657/+.0049.
Adding it raised return error in both tests. No new data held in reserve.

* Test a different recipient. At fixed grid times with B's last start 1–8 s
old, find two nonfocal codas with ≥3 clicks **by the decision**, whose
latest clicks are at least 200 ms old at the analysis cutoff t−0.2 s
(use prefixes through t−0.2, latest start no more than 2 s before t).
Require ≥100 ms common span by cutoff and no click coincidence within 2 ms
between the prefixes. Do not select on future B marks. If multiple pairs use
the one with the most recent later start then most recent earlier start.
No extra fit unless ≥20 flagged clocks and ≥5 marked targets on each panel
on at least 4/4/2 dates with flags. Compare the same baseline including
opening, both start counts and an overlap flag with the gap-centre score
added (prefixes, same shifts). Use the same 1 nat/1000 and date guards
as the first test, measured on flagged clocks. Anonymously labelled voices
only. A split single train can masquerade as two others.
* Test what B produces after participating. On part 4's cases predict
log next first inter-click interval from the same history plus up to
four previous log gaps of each train (repeat last available gap for
padding). Add a joint description: centring excess, fraction of adjacent
merged clicks switching voice and longest single-voice run divided by
total clicks. Use the same ridge and 5% rule and compare to repeating
B's first interval. This is a timing representation, one of many possible
encodings of the proposed joint sound.
* Challenge the 6/6 date start gains without motion by keeping all models
unchanged and refitting on each 10 ms grid offset through 190 ms.
Compare against an ordinary nonfocal click after a gap (same 0.6 s
as before) included with the baseline to test specificity of the opening.
* Check the gap fit on the one S07 stereo block using #914's clip join
and direction screen (>4 microseconds) if recoverable. This checks for
two directions, not two animals or independent evidence. Also report
weights by pair instead of by date, and a 10 ms exclusion for near-shared
clicks applied to both actual and shifted pairs. No change of the primary test.
