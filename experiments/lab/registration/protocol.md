# Do the same measured symbols move between publications?

The [1989, 1991 and 2001 readings](../fixture/README.md) and their
different apparent crossings were known when designing this check.
We fixed this plan before opening the 1982 plot or the new readings of
[Peters and Richmond, Figs. 8–9](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43).
The 1991 reprint of the 1989 plot is the positive control. This is a
study of plotting and copying, with no antenna calculation.

## Correspondence and holdout

Use only measured symbols. Label Burke's 1989 dots G0 through G9 and B0
through B14 in increasing abscissa within each component. For each other
edition separately, find the longest ordered correspondence to these labels
in each component, minimizing total absolute ordinate discrepancy on ties.
Veto differences above 0.40 mS or 0.03 in electrical length
($x=L/\lambda_0$). These broad limits exclude obvious unrelated dots.
Halve and double both limits to check sensitivity. Retain the unmatched list.
No nearest-neighbor pairing between G and B is allowed. The ordinate is a
matching criterion, so apparent vertical agreement is conditional.

For each chronological pair, withhold G4–G6 and B7–B9, the peak and
zero-crossing landmarks. For each coordinate independently, pool remaining
common labels and regress later on earlier centers by unweighted least
squares. Compare identity, translation, scale through the origin and
positive affine maps. Report signed and RMS held-out residuals with a
separate G/B check. Shift the target correspondence forward and backward
one shared label within each component, dropping unmatched ends, to see
what a bad correspondence can explain.

Also test if *any* map in each family can reconcile every corresponding
plotted interval. For centers $u,v$, reading allowances $d_u,d_v$ and
$v=a+bu$, require $|v-a-bu|\le d_v+b d_u$ with $b>0$. This is a
generous consistency test. Plots can share errors and the reading
allowances are neither laboratory uncertainties nor statistical intervals.

## Hypothetical frequency grids

For $L=203.2$ mm, express the horizontal scale as $f=x c_0/L$ in MHz.
For each plot, count markers whose horizontal allowance contains a multiple
of 50, 25 or 12.5 MHz. Include every symbol for this check. Compare the
fraction expected for uniform phase and the results over 200 common phase
shifts per grid. The finest grid tests how easily a flexible grid can fit.

Test a particular stepped pattern suggested by the **already seen**
1989 dot spacings. The following numbers in MHz are hypothetical labels
only, including the extra midpoint near the crossing.

| Component | Hypothetical labels in Burke order |
|---|---|
| G | 500, 550, 575, 600, 625, 637.5, 650, 675, 700, 750 |
| B | 350, 400, 450, 500, 550, 575, 600, 625, 637.5, 650, 675, 700, 750, 800, 850 |

For each plot, predict horizontal marker centers in MHz from these labels
using the same four map families. Only labels at or below 550 or at or above
700 MHz can determine the coefficients. Withhold all interior markers.
For a negative control, move all interior labels by +12.5 MHz with the same
outer anchors. Also translate the whole template by +10 MHz and rescale it
by 1.02 separately. With a free affine map these must yield identical
predictions, illustrating why alignment cannot identify absolute sweep
settings. Check the all-marker interval criterion for the main template.
Neither common labels nor a good spacing fit establish simultaneous
samples, the true frequencies or an instrument correction.
