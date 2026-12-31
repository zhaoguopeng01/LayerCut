"""Reproduce corrections from sparse planes on locally supplied review crops."""
from __future__ import annotations

import argparse
import csv
import hashlib
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

import layercut as lc


def verify(root):
    spec = Path(__file__).with_name("inputs.sha256")
    for line in spec.read_text().splitlines():
        expected, rel = line.split(maxsplit=1)
        if hashlib.sha256((root / rel).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Source bytes differ for {rel}")


def cases(root):
    verify(root)
    with (root / "edits.csv").open(newline="") as f:
        edits = list(csv.DictReader(f))
    with (root / "review" / "crop-index.csv").open(newline="") as f:
        sites = list(csv.DictReader(f))
    for meta in sites:
        site = meta["site"]
        folder = root / "review" / site
        img, labels, mask = [lc.read_stack(folder / f"{k}.tif")
                             for k in ("ct", "before", "changes")]
        shape = tuple(int(meta[k]) for k in ["depth","height","width"])
        if img.shape != shape or labels.shape != shape or mask.shape != shape:
            raise ValueError(site)
        origin = np.array([int(meta["origin_" + key]) for key in "zyx"])
        areas = {}
        whole = np.zeros(shape, bool)
        for item in edits:
            if item["site"] != site:
                continue
            coord = tuple(np.array([int(item[key]) for key in "zyx"]) - origin)
            if not all(0 <= v < n for v, n in zip(coord, shape)):
                raise ValueError("Edit outside declared crop.")
            if (item["sample"] != meta["sample"] or item["before"] != "1" or item["after"] != "0"
                    or whole[coord] or labels[coord] != 1 or img[coord] != int(item["ct"])):
                raise ValueError("Reference edit table does not match the volumes.")
            whole[coord] = True
            if item["area"] not in areas:
                areas[item["area"]] = np.zeros(shape, bool)
            areas[item["area"]][coord] = True
        if not np.array_equal(whole, mask != 0) or whole.sum() != int(meta["changed_voxels"]):
            raise ValueError("Mask disagreement.")
        for name, target in sorted(areas.items()):
            yield "main", meta["sample"], name, img, labels, target
        if site == "E07":
            # E06 and E07 are adjacent regions in the same sample.
            delta = np.loadtxt(root / "results" / "candidate-delta.csv", delimiter=",",
                               dtype=np.int32, skiprows=1)
            if (delta.shape != (459,5) or not np.all(delta[:,3:] == [1,0])
                    or len(np.unique(delta[:,:3],axis=0)) != len(delta)):
                raise ValueError("Unexpected edit format.")
            points = delta[:,:3] - origin
            retained = points[((points >= 0) & (points < np.array(shape))).all(1)]
            target = np.zeros(shape, bool)
            target[tuple(retained.T)] = True
            if (target.sum() != 290 or (target & whole).any()
                    or (labels[target] != 1).any()):
                raise ValueError("E06 overlap cannot be reproduced.")
            yield "partial", meta["sample"], "E06", img, labels, target


def sdf(s):
    inside = ndi.distance_transform_edt(np.pad(s, 1))[1:-1,1:-1]
    return inside - ndi.distance_transform_edt(~s) + np.where(s, -.5, .5)


def predictions(img, labels, target, axis, stride):
    dim = lc.AXES.index(axis)
    fg = np.moveaxis(labels, dim, 0) == 1
    truth = np.moveaxis(target, dim, 0)
    keys = np.flatnonzero(truth.any(axis=(1,2)))
    first, last = keys[0], keys[-1]
    if not stride:
        for index in keys:
            marks = np.zeros_like(truth)
            marks[index] = truth[index]
            copy = np.zeros_like(truth)
            copy[first:last+1] = truth[index]
            proposal = lc.suggest(img, labels, truth[index], axis=axis,
                                  start=first, stop=last, index=index)
            yield [index], truth, marks, {"copy": copy & fg,
                                       "guided": np.moveaxis(proposal, dim, 0)}
    else:
        chosen = np.unique(np.r_[keys[::stride], last])
        if len(chosen) == len(keys):
            return
        marks = np.zeros_like(truth)
        marks[chosen] = truth[chosen]
        copy = marks.copy()
        linear = marks.copy()
        for left,right in zip(chosen,chosen[1:]):
            d0, d1 = sdf(marks[left]), sdf(marks[right])
            for z in range(left + 1, right):
                f = (z-left)/(right-left)
                copy[z] = marks[left if f <= .5 else right]
                linear[z] = ((1-f)*d0 + f*d1 >= 0)
        proposal = lc.interpolate(img, labels, np.moveaxis(marks, 0, dim), axis=axis)
        alternative = lc.interpolate(img, labels, np.moveaxis(marks, 0, dim), axis=axis, method="linear")
        if not np.array_equal(np.moveaxis(alternative, dim, 0), linear & fg):
            raise ValueError("Local and full-plane signed distance interpolation differ.")
        yield chosen, truth, marks, {"copy": copy & fg, "linear": linear & fg,
                                     "guided": np.moveaxis(proposal, dim, 0)}


def run(root):
    rows = []
    for group,sample,area,img,labels,target in cases(root):
        for axis in lc.AXES:
            fg = np.moveaxis(labels, lc.AXES.index(axis), 0) == 1
            for stride in [0,2,3,4,5]:
                for chosen,truth,marks,preds in predictions(img,labels,target,axis,stride):
                    keep = np.ones(len(truth), bool)
                    keep[chosen] = False
                    ref = truth[keep]
                    for method, proposal in preds.items():
                        if not np.array_equal(proposal[chosen], marks[chosen]) or (proposal & ~fg).any():
                            raise RuntimeError("Seed or ignore check failed.")
                        guess = proposal[keep]
                        hit = int((guess & ref).sum())
                        total, proposed = int(ref.sum()), int(guess.sum())
                        rows.append(dict(group=group, sample=sample, region=area,
                                         axis=axis, stride=stride, marked_planes=len(chosen),
                                         first_mark=int(chosen[0]), given=int(marks.sum()),
                                         method=method, target=total, proposed=proposed,
                                         overlap=hit, extra=proposed-hit, missed=total-hit,
                                         dice=2*hit/(total+proposed)))
    return rows


def summary(rows):
    groups = defaultdict(list)
    for r in rows:
        for axis in (r["axis"], "all"):
            groups[(r["group"],r["stride"],axis,r["method"])].append(r)
    result = []
    for (scope,stride,axis,method),rs in sorted(groups.items()):
        target,proposed,overlap = (sum(r[k] for r in rs) for k in ("target","proposed","overlap"))
        result.append(dict(group=scope, stride=stride, axis=axis, method=method,
                           count=len(rs), mean_dice=round(np.mean([r["dice"] for r in rs]),6),
                           pooled_dice=round(2*overlap/(target+proposed),6),
                           overlap=overlap, extra=proposed-overlap, missed=target-overlap,
                           given=sum(r["given"] for r in rs), target=target))
    return result


def write_csv(path, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    raw = run(args.root)
    stats = summary(raw)
    write_csv(args.out / "runs.csv", raw)
    write_csv(args.out / "summary.csv", stats)
    print(f"{len(raw)} method runs. All recorded edits and CT values matched.")
    for r in stats:
        if r["axis"] == "all" or r["stride"] == 0:
            print(r["group"],r["stride"],r["axis"],r["method"],r["count"],
                  r["mean_dice"],r["pooled_dice"])
