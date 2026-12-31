# Evidence and reproduction

## What was measured

[Wittmoon’s issue 2144](https://github.com/ScrollPrize/villa/issues/2144) describes gaps between papyrus sheets that should be kept open. Published candidate removal masks provide a way to test how much of a proposed correction can be reconstructed from a small number of marked planes.

The main replay uses the [five-site correction package by Almightiey](https://github.com/Almightiey/vesuvius-surface-label-corrections/tree/2c91b31df3126162a6d844c7b820a7cbb9641cff). Each of its 1,665 proposed changes was matched to the recorded CT intensity and original foreground label. The regions come from three public Vesuvius surface-label samples. E04 and E05 each contain two separately marked areas. No model was trained for this implementation. Development and parameter exploration used these Z-plane examples. X and Y test the same regions in other orientations. Treat the results as a replay on a small selected set.

| Sample | Regions | Proposed edits |
|---|---|---:|
| sample_00379 | E04-A, E04-B, E05-A, E05-B | 464 |
| sample_00340 | E07 | 138 |
| sample_00137 | E08, E09 | 1,063 |

### One marked plane

Every occupied plane of a region serves once as the marked contour. Both methods receive the first and last occupied plane of the reference. This simulates an annotator specifying the span exactly. The mark itself is excluded from the score. The copy comparator repeats the marked shape and clips the result to existing foreground. Dice equals twice the intersection divided by the sum of the two mask sizes. The means below give each mark equal weight. Repeated planes and orientations are correlated.

| Direction | Marks tried | Copy | Guided |
|---|---:|---:|---:|
| Z | 33 | 0.593 | 0.673 |
| Y | 88 | 0.388 | 0.535 |
| X | 83 | 0.455 | 0.579 |
| All | 204 | 0.448 | 0.575 |

Pooling the repeated voxel counts across all 204 trials gives 0.500 and 0.631, respectively. The large E04-B region benefits. The smaller E04-A region gets worse on average. With the E04-A mark on local Z plane 29 the brightness filter and continuity rule blocked every extension. The copy scored 0.791 and the guided extension scored zero. Inspect a second plane if the scan changes intensity suddenly.

### Interpolating several marks

The first occupied plane is marked, then every second, third, fourth or fifth occupied plane, and always the last. Only region–axis pairs with an unmarked target are scored. The comparator copies the nearest mark, choosing the earlier plane for ties. Linear uses interpolation of signed distance fields. All three methods are restricted to original foreground and are evaluated on unmarked planes only.

| Marking interval | Region–axis pairs | Nearest | Linear | Guided |
|---|---:|---:|---:|---:|
| 2 | 19 | 0.760 | **0.866** | 0.858 |
| 3 | 19 | 0.758 | 0.706 | **0.824** |
| 4 | 19 | 0.725 | 0.631 | **0.801** |
| 5 | 19 | 0.698 | 0.557 | **0.758** |

Guidance trades some precision for greater coverage. At interval four it proposed 607 voxels outside the reference and missed 469 reference voxels, compared with 279 and 1,008 for nearest copying. Those totals count repeated views. Never assume a larger mask is a better cut.

### Narrowing the proposals for review

After the initial replay I added two filters. One keeps proposals supported by at least two of nearest, linear and guided, the other requires all three. They use the same marks, so the votes are correlated. The following counts are pooled across the 19 eligible views of the main regions at interval four. Multiple views can count the same physical voxel.

| Method | In reference | Outside reference | Missed | Mean Dice |
|---|---:|---:|---:|---:|
| Guided | 2,963 | 607 | 469 | 0.801 |
| Majority | 2,586 | 224 | 846 | 0.751 |
| Unanimous | 1,991 | 91 | 1,441 | 0.590 |

At interval two, majority had 154 extra and 311 missed versus 352 extra and 190 missed for guided. Average Dice was 0.866 and 0.858, respectively. On partial E06 at interval four, majority reduced extra proposals from 208 to 92 with 385 missed rather than 311. Reducing proposals can increase the work of filling gaps. These are exploratory comparisons, with no estimate of minutes saved. [All voting runs](vote-runs.csv) and [summaries](vote-summary.csv) include every interval and the baseline reruns.

### Partial E06 transfer check

[NastyaVicodin’s separate E06 proposal](https://github.com/NastyaVicodin/vesuvius-e06-candidate/tree/5f3503b4f04c5bf82c569999e714e05a90948fb2) contains 459 changes. Only 290 lie inside the available E07 scan crop. All 290 land on foreground and none overlaps an E07 edit. E06 tests another author’s proposed geometry, in an adjacent part of the same sample. The crop cuts through the target. Do not extrapolate these numbers to E06 as a whole.

| Schedule | Trials | Copy | Linear | Guided |
|---|---:|---:|---:|---:|
| One plane | 63 | 0.198 | — | 0.221 |
| Every 2 | 3 | 0.620 | 0.659 | 0.584 |
| Every 3 | 3 | 0.601 | 0.491 | 0.575 |
| Every 4 | 3 | 0.525 | 0.373 | 0.568 |
| Every 5 | 3 | 0.543 | 0.279 | 0.516 |

For narrow, oblique traces, keep marks close and check the linear alternative. Anatomical validity, human time savings, training improvements and downstream ink recovery were not measured.

## Replay from source files

The source volumes and change lists are not bundled. Obtain authorized copies from the pinned archives above. Preserve their internal paths in a fresh folder named `inputs`.

| Source | Paths inside inputs |
|---|---|
| Almightiey | `edits.csv`, `review/crop-index.csv`, and `before.tif`, `ct.tif`, `changes.tif` under each of `review/E04/`, `review/E05/`, `review/E07/`, `review/E08/`, `review/E09/` |
| NastyaVicodin | `results/candidate-delta.csv` |

The benchmark checks all input files against [the SHA-256 manifest](inputs.sha256). It separately checks the full-plane signed-distance calculation against the implementation offered by the application. Run from this folder.

```sh
python3 -B -m unittest -v
python3 -B benchmark.py inputs replay
diff -u summary.csv replay/summary.csv
diff -u runs.csv replay/runs.csv
python3 -B chart.py > replay/overview.svg
python3 -B plate.py > replay/preview.svg
python3 -B agreement.py inputs voting
diff -u vote-runs.csv voting/vote-runs.csv
diff -u vote-summary.csv voting/vote-summary.csv
```

The 798 original method runs consist of 267 one-mark trials with two methods and 88 multi-mark trials with three. The [individual rows](runs.csv) and [summary](summary.csv) record proposal counts and errors. The voting check separately records 440 method runs, including the 264 repeated baseline runs. The no-data tests include 72 randomized geometry checks, source validation, selection rejection, TIFF round trips and simulated viewer interaction across all axes. The JavaScript tests use a minimal mock document. They do not test browser layout or the download dialog.

Tested on macOS arm64 with Python 3.12.2, NumPy 2.4.1, SciPy 1.17.0, Pillow 11.3.0 and Node.js 24.14.0.

## Attribution and data terms

The underlying CT and surface labels come from the [Vesuvius Challenge](https://scrollprize.org/data_datasets), with the [surface data description](https://scrollprize.org/data/datasets/surface-labels-README.md) and [data terms](https://dl.ash2txt.org/LICENSE.txt). See the source repositories for attribution and permissions on the candidate changes. The data contributors identify [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) for the derived crop material. Keep those conditions for data-derived results. This package contains original program code, aggregate measurements and a score chart. It does not grant permission to redistribute the input volumes.

For EduceLab-Scrolls material, the underlying data credit is EduceLab, University of Kentucky. Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). [EduceLab-Scrolls. Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT](https://doi.org/10.48550/arXiv.2304.02084). Data used in the preparation of this analysis were obtained from the Vesuvius Challenge public surface-label collection via the credited crop package. The individual samples do not establish a complete acquisition history.
