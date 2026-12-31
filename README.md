# LayerCut

A reviewer sees a dark gap between two papyrus sheets, but the surface label runs straight across it. LayerCut takes an example of the unwanted bridge on one or more planes and proposes matching removals nearby. Inspect the proposals alongside the CT, keep the edits you agree with and save a new label stack. The source stays unchanged.

**Use this after identifying an erroneous bridge.** A dark trough can also lie inside a real sheet. The method cannot establish sheet identity. No voxel is selected for removal when review opens.

![Synthetic example showing a false bridge, the proposed edit and a preview](preview.svg)

## A five-minute trial

For a quick look, [download the synthetic viewer](demo.html) using the **Download raw file** button, then open it locally. The commands below regenerate the same demo and let you apply and reverse your choices.

Run from this folder using Python 3.10 or later with NumPy, SciPy and Pillow. The optional viewer logic tests also use Node.js 18 or later.

```sh
python3 -m pip install -r requirements.txt
python3 -B layercut.py demo trial
```

Open `trial/review/review.html` in a browser. This sample uses two synthetic sheets. On the marked plane, toggle a few orange pixels to green. Step through the stack with the arrow keys, select a few more and preview the result. **Save selection** exports a local JSON file. Put it beside the script as `selection.json` for these commands.

```sh
python3 -B layercut.py apply --labels trial/input.tif \
  --proposal trial/review/proposal.json --selection selection.json --out accepted
python3 -B layercut.py undo --labels accepted/labels.tif \
  --audit accepted/audit.json --out restored.tif
```

Only approved foreground voxels change from 1 to 0. Undo checks the edited array and verifies that the restored array matches the original. All output paths must be fresh. The writer preserves voxel values, order and dimensions. It does not carry over TIFF metadata, compression or physical calibration. Preserve the original metadata separately.

## Mark a real bridge

Use aligned single-channel **uint8 TIFF** stacks in ZYX order. Label codes are 0 for background, 1 for surface and 2 for ignored regions. Pixel indices and plane bounds are zero-based and inclusive. Use a small ROI with comparable sampling on each axis. The tool assumes the original 8-bit CT scale.

**One plane.** Mark the false surface on the selected slice with a binary TIFF (1 or 255 for removal, 0 elsewhere). Every mark must fall on label 1. Choose a short start and stop range observed in the scan. For an axial mark this is a YX image. For a Y or X mark it is ZX or ZY, respectively.

```sh
python3 -B layercut.py propose --ct trial/ct.tif --labels trial/input.tif \
  --seed trial/mark.tif --axis z --index 7 --start 3 --stop 11 --out one-plane
```

**Several planes.** For a winding or narrow bridge mark two or more cross-sections in a binary TIFF stack matching the label volume. A completely empty plane between marked planes means unknown. Split a repair into separate runs if it must stop between marks. The software proposes nothing beyond the first or last marked plane. Use `--method linear` to inspect a signed-distance interpolation instead. It performed particularly well when only one plane needed inference between marks.

```sh
python3 -B layercut.py between --ct ct.tif --labels labels.tif \
  --marks strokes.tif --axis z --method guided --out between-planes
```

### Choose how conservative to be

In the `between` command, change `--method` and choose a fresh `--out` for each trial.

| Method | What can be proposed |
|---|---|
| `guided` | Follow the scan intensity, geometry and connectivity from the marks. This is the default. |
| `linear` | Interpolate distances to the marked edges, without intensity filtering. |
| `majority` | Require at least two votes from guided, linear and the nearest marked slice. |
| `unanimous` | Review only voxels proposed by all three methods. This can leave much of a bridge intact. |

For example, in the every-fourth-plane replay, majority voting cut proposals outside the reference from 607 to 224 but missed 846 reference voxels instead of 469. Choose guided when you want to inspect a broader set. Use majority for a shorter first pass. All modes still need human review. The three estimates share inputs and can make the same mistake.

Each review folder includes a mask of every proposal, the edit manifest and the private offline viewer. Keep that folder private. Its HTML embeds local CT and label samples. Restrict review to a smaller crop if the embedded volume would exceed 12 million voxels. Only use data that you are allowed to process.

## How it works

The one-plane mode builds a signed distance from the painted edge, with half-pixel centering. A capped change in radius tapers the profile toward the two chosen endpoints. The local change in foreground density nudges it toward supporting labels. Brighter material is penalized relative to the marked CT intensities. Voxels above the marked 90th percentile plus 1.5 standard deviations are excluded, with a five-unit floor on the standard deviation. Between neighboring planes only connected regions that touch the preceding proposal may continue.

The multi-plane mode blends two signed distances clipped at two pixels and interpolates the intensity reference between neighboring marks. Only 26-connected proposals reaching a marked plane survive. The optional linear comparator uses full signed distances without the CT or connectivity filters. All modes preserve existing background and ignore labels, and keep the example contours exact. An accepted edit can change topology. Inspect it in a volume viewer before treating it as a training label.

## What the replays show

On seven public candidate edit regions, 204 choices of one marked plane gave a mean Dice overlap of **0.575** on the other planes. Copying the marked contour into the same range and clipping it to the original surface gave **0.448**. The guided method did better in 189 choices, worse in 14 and tied once. None of these numbers establishes that the candidate changes are anatomically correct.

![Mean overlap by edited region](overview.svg)

The separate partial E06 case is a warning against extending a mark too far. Mean overlap reached only 0.221. For the main regions, marking every fourth occupied plane and the last raised mean guided overlap to 0.801 across 19 eligible region–axis pairs. The extra marks give more information. Compare methods within the same marking schedule.

See [Evidence, sources and reproduction](EVIDENCE.md) for all methods and negative cases. The application runs locally without a model, network requests or a GPU.


## License

[MIT](LICENSE) covers the original software and synthetic demonstration. See the [source credits](EVIDENCE.md#attribution-and-data-terms) for the separate conditions on the source data and derived measurements. No real scans or annotation masks are distributed.
