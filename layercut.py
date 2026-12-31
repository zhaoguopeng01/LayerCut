"""Sparse, reviewable edits to papyrus surface annotations in ZYX order.

The tool proposes deletion of false foreground at a reviewer-identified
inter-sheet gap. It never inserts foreground or edits the source file.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageSequence
from scipy import ndimage as ndi

AXES = "zyx"


def _check_labels(labels):
    if labels.ndim != 3 or 0 in labels.shape or labels.dtype != np.uint8:
        raise ValueError("Need a nonempty ZYX uint8 label volume.")
    if labels.max() > 2:
        raise ValueError("Only 0 (background), 1 (surface), 2 (ignore) are supported.")


def _check_range(axis, start, stop, index, size):
    if not isinstance(axis, str) or axis not in tuple(AXES):
        raise ValueError("Axis must be z, y or x.")
    if any(type(n) not in (int, np.int32, np.int64) for n in (start, stop, index)):
        raise ValueError("Indices must be integers.")
    if not 0 <= start <= index <= stop < size:
        raise ValueError("Use inclusive bounds containing the marked slice.")


def suggest(ct, labels, seed, *, start, stop, index, axis="z"):
    """Return a boolean ZYX proposal containing the seed, without modifying inputs.

    The seed is a boolean plane. For z, y and x its axes are YX, ZX and ZY.
    Require the input intensities in their original 8-bit scale.
    """
    _check_labels(labels)
    if ct.shape != labels.shape or ct.dtype != np.uint8:
        raise ValueError("CT must have the same shape and uint8 type as the labels.")
    if axis not in tuple(AXES):
        raise ValueError("Unknown axis.")
    dim = AXES.index(axis)
    _check_range(axis, start, stop, index, labels.shape[dim])
    image = np.moveaxis(ct, dim, 0)
    code = np.moveaxis(labels, dim, 0)
    if seed.dtype != np.bool_ or seed.shape != code.shape[1:] or not seed.any():
        raise ValueError("Seed must be a nonempty boolean mask of the specified plane.")
    if (code[index][seed] != 1).any():
        raise ValueError("Seeds may only lie on label 1.")
    # A score can move a contour by at most 3.75 pixels. Eight pixels
    # of context also cover the Gaussian's four-pixel finite support.
    pts = np.argwhere(seed)
    window = tuple(slice(int(max(lo - 8, 0)), int(hi + 9))
                   for lo, hi in zip(pts.min(0), pts.max(0)))
    region = (slice(int(start), int(stop) + 1), *window)
    source = seed[window]
    fg = code[region] == 1
    target_ct = image[region].astype(np.float64)
    anchor = int(index - start)
    depth = len(fg)

    padded = np.pad(source, 1, mode="constant")
    inside = ndi.distance_transform_edt(padded)[1:-1, 1:-1]
    outside = ndi.distance_transform_edt(~source)
    signed = inside - outside + np.where(source, -0.5, 0.5)
    height = (2.0 * np.arange(depth) + 1 - depth) / depth
    radius = np.sqrt(1.0 - height**2)
    shift = np.clip((radius / radius[anchor] - 1) * np.sqrt(source.sum()) / 4, -2, 2)

    support = ndi.gaussian_filter(fg.astype(float), sigma=(0, 1, 1))
    samples = target_ct[anchor][source]
    contrast = (np.percentile(samples, 90) - target_ct) / max(5., np.std(samples))
    score = (signed + shift[:, None, None] + 0.25
             + support - support[anchor] + 0.25 * np.clip(contrast, -2., 2.))
    proposal = fg & (score >= 0) & (contrast >= -1.5)
    proposal[anchor] = source
    # Never jump an empty plane. Follow the seed in both directions,
    # keeping only target-plane islands adjacent to an accepted island.
    footprint = np.ones((3, 3), dtype=bool)
    for step in (-1, 1):
        for z in range(anchor + step, -1 if step == -1 else depth, step):
            near = ndi.binary_dilation(proposal[z - step], structure=footprint)
            proposal[z] = ndi.binary_propagation(
                near & proposal[z], mask=proposal[z], structure=footprint)
    out = np.zeros_like(code, dtype=bool)
    out[region] = proposal
    return np.moveaxis(out, 0, dim)


def interpolate(ct, labels, marks, *, axis="z", method="guided"):
    """Interpolate a stack of two or more binary correction planes.

    Empty layers between nonempty masks are unknown. No proposals are made
    outside the marked span. Routes through ignored labels are disallowed.
    """
    _check_labels(labels)
    if ct.shape != labels.shape or ct.dtype != np.uint8:
        raise ValueError("Need a matching uint8 CT volume.")
    if axis not in tuple(AXES):
        raise ValueError("Unknown axis.")
    if method not in ("guided", "linear"):
        raise ValueError("Choose guided or linear.")
    if marks.shape != labels.shape or marks.dtype != np.bool_ or np.any(labels[marks] != 1):
        raise ValueError("Mark surface voxels only in a matching boolean volume.")
    dim = AXES.index(axis)
    seeds = np.moveaxis(marks, dim, 0)
    image = np.moveaxis(ct, dim, 0)
    code = np.moveaxis(labels, dim, 0)
    keys = np.flatnonzero(seeds.any(axis=(1, 2)))
    if len(keys) < 2:
        raise ValueError("Mark two or more distinct planes.")
    result = seeds.copy()
    for i, j in zip(keys, keys[1:]):
        if j <= i + 1:
            continue
        points = np.argwhere(seeds[i] | seeds[j])
        box = tuple(slice(int(max(lo-8, 0)), int(hi+9))
                    for lo, hi in zip(points.min(0), points.max(0)))
        seg = (slice(int(i), int(j+1)), *box)
        raw = image[seg]
        fg = code[seg] == 1
        if method == "guided":
            support = ndi.gaussian_filter(fg.astype(float), (0, 1, 1))

        def stats(k):
            m = seeds[k][box]
            d = ndi.distance_transform_edt(np.pad(m, 1))[1:-1, 1:-1]
            d -= ndi.distance_transform_edt(~m)
            d += np.where(m, -0.5, 0.5)
            v = image[k][box][m]
            return (np.clip(d, -2., 2.) if method == "guided" else d,
                    np.percentile(v, 90), max(5., np.std(v)))

        d0, q0, s0 = stats(i)
        d1, q1, s1 = stats(j)
        y = result[seg]
        for z in range(1, j-i):
            f = z / (j-i)
            if method == "linear":
                y[z] = ((1-f)*d0 + f*d1 >= 0) & fg[z]
                continue
            evidence = ((1-f) * q0 + f * q1 - raw[z]) / ((1-f) * s0 + f * s1)
            change = support[z] - (1-f)*support[0] - f*support[-1]
            value = (1-f)*d0 + f*d1 + change + 0.25 + 0.25*np.clip(evidence, -2., 2.)
            y[z] = (value >= 0) & (evidence >= -1.5) & fg[z]
        # Restrict to islands reachable from one of the supplied planes.
        if method == "guided":
            pins = seeds[seg]
            y[:] = ndi.binary_propagation(pins, structure=np.ones((3, 3, 3), bool), mask=y)
    return np.moveaxis(result, 0, dim)


def vote(ct, labels, marks, *, axis="z", method="majority"):
    """Require two or three geometric estimates to agree before review.

    The votes are correlated. Agreement is a visual aid, not a probability.
    Ties in nearest-plane distance go to the earlier mark.
    """
    if method not in ("majority", "unanimous"):
        raise ValueError("Choose majority or unanimous.")
    a = interpolate(ct, labels, marks, axis=axis, method="guided")
    b = interpolate(ct, labels, marks, axis=axis, method="linear")
    dim = AXES.index(axis)
    pins = np.moveaxis(marks, dim, 0)
    keys = np.flatnonzero(pins.any(axis=(1, 2)))
    near = np.zeros_like(pins)
    for left, right in zip(keys, keys[1:]):
        mid = (left + right) // 2
        near[left:mid+1] = pins[left]
        near[mid+1:right+1] = pins[right]
    c = np.moveaxis(near, 0, dim) & (labels == 1)
    if method == "unanimous":
        return a & b & c
    return (a & b) | ((a | b) & c)


def read_stack(path):
    with Image.open(path) as stream:
        if stream.format != "TIFF" or stream.mode != "L":
            raise ValueError("Use a grayscale, 8-bit TIFF stack.")
        volume = np.empty((stream.n_frames, stream.height, stream.width), np.uint8)
        for i, frame in enumerate(ImageSequence.Iterator(stream)):
            if frame.size != (volume.shape[2], volume.shape[1]) or frame.mode != "L":
                raise ValueError("Inconsistent TIFF planes.")
            volume[i] = np.asarray(frame)
    return volume


def write_stack(path, array):
    if array.ndim != 3 or array.dtype != np.uint8:
        raise ValueError("Stack must be ZYX uint8.")
    with Path(path).open("x+b") as target:
        images = (Image.fromarray(frame) for frame in array)
        next(images).save(target, format="TIFF", save_all=True, append_images=images,
                          compression="tiff_deflate")
    if not np.array_equal(read_stack(path), array):
        raise IOError("Saved TIFF did not round trip.")


def digest(array):
    h = hashlib.sha256()
    h.update(str(array.shape).encode("ascii"))
    h.update(array.dtype.str.encode("ascii"))
    h.update(array.tobytes(order="C"))
    return h.hexdigest()


def _digest_json(obj):
    content = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(content.encode("utf-8")).hexdigest()


def _write_json(path, data):
    with Path(path).open("x", encoding="utf-8") as f:
        json.dump(data, f, separators=(",", ":"), allow_nan=False)
        f.write("\n")


def _read_json(path):
    with Path(path).open(encoding="utf-8") as f:
        return json.load(f)


def _coords(values, shape):
    if not isinstance(values, list) or not values:
        raise ValueError("No approved voxels.")
    for p in values:
        if not isinstance(p, list) or len(p) != 3 or any(
            type(x) is not int or not 0 <= x < dim for x, dim in zip(p, shape)
        ):
            raise ValueError("Invalid ZYX coordinate.")
    if len({tuple(p) for p in values}) != len(values):
        raise ValueError("Duplicate coordinate.")
    return tuple(np.asarray(values).T)


def propose(ct, labels, seed, *, start, stop, index, axis, out):
    guess = suggest(ct, labels, seed, start=start, stop=stop, index=index, axis=axis)
    return make_review(ct, labels, guess, axis, [int(index)], start, stop, out)


def make_review(ct, labels, guess, axis, marked, start, stop, out, method="single"):
    index = marked[(len(marked)-1)//2]
    manifest = {"kind": "layercut-1", "marked": marked, "method": method, "source": digest(labels), "ct": digest(ct),
                "shape": list(labels.shape), "axis": axis, "index": int(index),
                "range": [int(start), int(stop)], "zyx": np.argwhere(guess).tolist()}
    key = _digest_json(manifest)
    # The offline review includes only the local neighbourhood, never the full volume.
    dim = AXES.index(axis)
    native = np.argwhere(np.moveaxis(guess, dim, 0))[:, 1:]
    low = np.maximum(0, native.min(0) - 16)
    high = native.max(0) + 17
    box = (slice(int(start), int(stop)+1), *[slice(int(l), int(r)) for l, r in zip(low, high)])
    def crop(a):
        return np.moveaxis(a, dim, 0)[box]
    def b64(a):
        return base64.b64encode(a.tobytes(order="C")).decode("ascii")
    if crop(ct).size > 12_000_000:
        raise ValueError("Choose a smaller correction region for local review.")
    panels = {"key": key, "marked": marked, "axis": axis, "index": int(index), "start": int(start),
              "origin": low.tolist(), "shape": list(crop(ct).shape),
              "scan": b64(crop(ct)), "label": b64(crop(labels)), "proposal": b64(crop(guess))}
    html = Path(__file__).with_name("viewer_template.html.in").read_text(encoding="utf-8")
    if html.count("/*LOCAL_VOLUME*/") != 1:
        raise ValueError("Invalid review template.")
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=False)
    _write_json(dest / "proposal.json", manifest)
    (dest / "review.html").write_text(html.replace("/*LOCAL_VOLUME*/", json.dumps(panels)),
                                      encoding="utf-8")
    write_stack(dest / "proposed_mask.tif", guess.astype(np.uint8))
    return int(guess.sum())


def apply(labels, proposal, selection, out):
    _check_labels(labels)
    if (proposal.get("kind") != "layercut-1" or proposal.get("source") != digest(labels)
            or proposal.get("shape") != list(labels.shape)):
        raise ValueError("Wrong source labels.")
    if selection.get("proposal") != _digest_json(proposal):
        raise ValueError("This selection belongs to a different proposal.")
    ids = _coords(proposal["zyx"], labels.shape)
    if not np.all(labels[ids] == 1):
        raise ValueError("Invalid source values in proposal.")
    edits = selection.get("zyx")
    where = _coords(edits, labels.shape)
    approved = set(map(tuple, edits))
    if not approved.issubset(set(map(tuple, proposal["zyx"]))):
        raise ValueError("Selection contains edits outside the proposal.")
    new = labels.copy()
    new[where] = 0
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=False)
    _write_json(dest / "audit.json", {"kind": "layercut-accepted-1", "source": digest(labels),
                                      "result": digest(new), "proposal": _digest_json(proposal),
                                      "zyx": edits})
    write_stack(dest / "labels.tif", new)
    return len(edits)


def undo(labels, audit, out):
    _check_labels(labels)
    if audit.get("kind") != "layercut-accepted-1" or audit.get("result") != digest(labels):
        raise ValueError("Wrong edited volume.")
    where = _coords(audit["zyx"], labels.shape)
    restored = labels.copy()
    restored[where] = 1
    if not np.all(labels[where] == 0) or digest(restored) != audit.get("source"):
        raise ValueError("Audit does not restore the original array.")
    write_stack(out, restored)
    return len(audit["zyx"])


def demo(out):
    """Create a local, synthetic annotation example with no scan data."""
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=False)
    z, y, x = np.indices((15, 55, 73))
    center = 26 + np.rint(2 * np.sin(x / 8)).astype(int)
    sheet = np.logical_or(abs(y-center+6) <= 1, abs(y-center-6) <= 1)
    false = (((z-7)/5)**2 + ((x-35)/9)**2 < 1) & (abs(y-center) <= 5) & ~sheet
    labels = (sheet | false).astype(np.uint8)
    labels[:, :2, :] = 2
    rng = np.random.default_rng(45)
    ct = np.clip(50. + 100.*ndi.gaussian_filter(sheet.astype(float), .9)
                 + rng.normal(0, 5, sheet.shape), 0, 255).astype(np.uint8)
    write_stack(dest / "ct.tif", ct)
    write_stack(dest / "input.tif", labels)
    write_stack(dest / "mark.tif", false[7:8].astype(np.uint8))
    return propose(ct, labels, false[7], axis="z", start=3, stop=11, index=7,
                   out=dest / "review")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    cmds = p.add_subparsers(dest="action", required=True)
    d = cmds.add_parser("demo", help="Build a synthetic review folder.")
    d.add_argument("out")
    s = cmds.add_parser("propose", help="Suggest removal of a suspected false bridge.")
    for key in ("ct", "labels", "seed", "out"):
        s.add_argument("--" + key, required=True)
    for key in ("index", "start", "stop"):
        s.add_argument("--" + key, type=int, required=True)
    s.add_argument("--axis", choices=tuple(AXES), default="z")
    multi = cmds.add_parser("between", help="Interpolate a stack of marked planes.")
    for key in ("ct", "labels", "marks", "out"):
        multi.add_argument("--" + key, required=True)
    multi.add_argument("--axis", choices=tuple(AXES), default="z")
    multi.add_argument("--method", choices=("guided","linear","majority","unanimous"), default="guided")
    a = cmds.add_parser("apply", help="Apply a reviewed selection to a fresh TIFF.")
    u = cmds.add_parser("undo", help="Restore an accepted volume to another fresh TIFF.")
    for parser, names in ((a, ("labels","proposal","selection","out")),
                          (u, ("labels","audit","out"))):
        for key in names:
            parser.add_argument("--" + key, required=True)
    args = p.parse_args()
    if args.action == "demo":
        print(f"Proposed {demo(args.out)} voxels. Open {args.out}/review/review.html.")
    elif args.action == "propose":
        mark = read_stack(args.seed)
        if len(mark) != 1 or not np.isin(mark, [0, 1, 255]).all():
            p.error("The seed must be a single binary TIFF plane (0, 1 or 255).")
        n = propose(read_stack(args.ct), read_stack(args.labels), mark[0] != 0,
                    start=args.start, stop=args.stop, index=args.index,
                    axis=args.axis, out=args.out)
        print(f"Proposed {n} voxels. Open {args.out}/review.html.")
    elif args.action == "between":
        marks = read_stack(args.marks)
        if not np.isin(marks, [0, 1, 255]).all():
            p.error("Use binary marks (0, 1 or 255).")
        ct, labels = read_stack(args.ct), read_stack(args.labels)
        estimator = vote if args.method in ("majority", "unanimous") else interpolate
        guess = estimator(ct, labels, marks != 0, axis=args.axis, method=args.method)
        marked = np.flatnonzero(np.moveaxis(marks, AXES.index(args.axis), 0).any((1, 2))).tolist()
        n = make_review(ct, labels, guess, args.axis, marked, marked[0], marked[-1], args.out, args.method)
        print(f"Proposed {n} voxels. Open {args.out}/review.html.")
    elif args.action == "apply":
        n = apply(read_stack(args.labels), _read_json(args.proposal),
                  _read_json(args.selection), args.out)
        print(f"Wrote {n} removals to {args.out}/labels.tif.")
    else:
        n = undo(read_stack(args.labels), _read_json(args.audit), args.out)
        print(f"Restored {n} voxels and verified the original array.")


if __name__ == "__main__":
    main()
