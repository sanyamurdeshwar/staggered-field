# Altermagnet labels: ours vs amcheck vs spinspg

2535 MAGNDATA files. Of the 2355 structures all three tools could check, **2352 (99.9%) get identical labels** (per collinear subsystem for non-collinear structures).

| Outcome | Structures |
|---|---|
| collinear: a standard tool timed out | 4 |
| collinear: all three agree | 1415 |
| collinear: disagree | 2 |
| non-collinear (per subsystem): a standard tool timed out | 1 |
| non-collinear (per subsystem): all three agree | 937 |
| non-collinear (per subsystem): disagree | 1 |
| skipped: incommensurate | 173 |
| skipped: unreadable | 2 |

Conventions: spinspg is given the up/down pattern along each spin axis (small spin-orbit canting removed), matching the non-relativistic definition the other two use; amcheck's 'no antiferromagnetic orbit' error counts as 'not symmetry-compensated'.

## Disagreements

| MAGNDATA | ours | amcheck | spinspg | Explanation |
|---|---|---|---|---|
| 2.15 | not symmetry-compensated | conventional AFM | not symmetry-compensated | Method difference, not an error. amcheck judges each Wyckoff orbit separately and finds one orbit whose up and down spins are related by a translation or inversion. No single operation reverses the whole spin arrangement, so as a whole the structure is not symmetry-compensated, which is what our check and spinspg (the full spin-group tool) report. |
| 2.26 | not symmetry-compensated | conventional AFM | not symmetry-compensated | Same method difference as 2.15. |
| 3.27 | not symmetry-compensated x96 | not symmetry-compensated x96 | not symmetry-compensated x95; spinspg error:  | Tool failure, not a disagreement: spinspg raised an error on 1 of the 96 collinear subsystems and agrees on the other 95; amcheck agrees with our check on all 96. |

## Timeouts (5)

Large cells where amcheck or spinspg exceeded the time limit; our label is unchecked for these: 1.415, 1.561, 1.564, 1.652, 1.695
