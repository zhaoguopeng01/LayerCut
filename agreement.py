"""Compare majority voting and strict intersection at fixed marking intervals."""
import argparse
from pathlib import Path
import numpy as np
import layercut as lc
from benchmark import cases, predictions, summary, write_csv


def run(root):
    out = []
    for group, sample, name, image, labels, target in cases(root):
        for axis in lc.AXES:
            for interval in (2, 3, 4, 5):
                for pins, truth, seed, choices in predictions(image, labels, target, axis, interval):
                    votes = np.stack(list(choices.values())).sum(axis=0)
                    candidates = dict(choices, majority=votes >= 2, unanimous=votes == 3)
                    for method, mask in candidates.items():
                        if method in ("majority", "unanimous"):
                            dim = lc.AXES.index(axis)
                            trial = lc.vote(image, labels, np.moveaxis(seed, 0, dim),
                                            axis=axis, method=method)
                            np.testing.assert_array_equal(mask, np.moveaxis(trial, dim, 0))
                        keep = np.ones(len(truth), bool)
                        keep[pins] = False
                        actual = truth[keep]
                        selection = mask[keep]
                        n, m = int(actual.sum()), int(selection.sum())
                        correct = int((actual & selection).sum())
                        out.append(dict(group=group, sample=sample, region=name, axis=axis,
                                        stride=interval, method=method, target=n, proposed=m,
                                        given=int(seed.sum()), overlap=correct,
                                        extra=m-correct, missed=n-correct, dice=2*correct/(n+m)))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    rows = run(a.inputs)
    stats = [r for r in summary(rows) if r["axis"] == "all"]
    a.output.mkdir(parents=True, exist_ok=False)
    write_csv(a.output / "vote-runs.csv", rows)
    write_csv(a.output / "vote-summary.csv", stats)
    for r in stats:
        print(*(r[k] for k in ("group", "stride", "method", "count", "mean_dice",
                               "overlap", "extra", "missed")))
