"""Generate a compact, synthetic before/proposal/preview plate."""
import tempfile
from pathlib import Path
import numpy as np
import layercut as lc


def preview():
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp) / "example"
        lc.demo(dest)
        m = lc.read_stack(dest / "input.tif")[7] == 1
        proposed = lc.read_stack(dest / "review/proposed_mask.tif")[7] == 1
    doc = ['<svg xmlns="http://www.w3.org/2000/svg" width="924" height="238" viewBox="0 0 924 238" role="img" aria-labelledby="title desc">',
           '<title id="title">Opening a gap on a simulated slice</title>',
           '<desc id="desc">The original surface mask merges two layers. Orange marks are selected by a reviewer. The preview shows the mask with the selected bridge removed.</desc>',
           '<rect width="924" height="238" fill="#0c1a23"/>',
           '<g font-family="system-ui, sans-serif"><text x="20" y="28" fill="#75d9bf" font-size="12" letter-spacing="1.4">SYNTHETIC EXAMPLE  /  Z = 7</text>']
    for i,title in enumerate(["Original mask", "Proposed removal", "Preview if accepted"]):
        x=20+i*300
        doc.append(f'<text x="{x}" y="60" font-size="18" fill="#edf6fa" font-weight="600">{title}</text>')
        doc.append(f'<rect x="{x}" y="78" width="284" height="134" fill="#142c39" rx="5"/>')
        layers=[(m, "#72afc9")] if i==0 else [(m & ~proposed, "#72afc9")]
        if i==1:
            layers.append((proposed, "#ffb26c"))
        for mask, col in layers:
            paths=[]
            for y,row in enumerate(mask[12:44,2:71]):
                indices=np.flatnonzero(np.diff(np.r_[False,row,False]))
                for a,b in zip(indices[::2],indices[1::2]):
                    paths.append(f'M{x+4+a*4} {81+y*4}h{4*(b-a)}v4H{x+4+a*4}Z')
            doc.append(f'<path fill="{col}" d="{"".join(paths)}"/>')
    return '\n'.join(doc+["</g></svg>"])


if __name__=="__main__":
    print(preview())
