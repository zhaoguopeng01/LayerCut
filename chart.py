"""Render the region scores in runs.csv without source voxels."""
from pathlib import Path
from statistics import mean
import csv

def make(csv_path):
    with csv_path.open(newline="") as f:
        data=[r for r in csv.DictReader(f) if r["stride"]=="0"]
    regions=list(dict.fromkeys(r["region"] for r in data if r["group"]=="main"))+["E06"]
    out=['''<svg xmlns="http://www.w3.org/2000/svg" width="820" height="510" viewBox="0 0 820 510" role="img" aria-labelledby="title desc">
<title id="title">Candidate edit agreement by region, one marked plane</title>
<desc id="desc">Mean Dice is higher with guidance in six of seven full regions. Region E04-A favors copying. Only a fraction of the E06 reference is inside the available crop.</desc>
<rect width="820" height="510" fill="#fcfcf9"/>
<g font-family="system-ui, sans-serif" fill="#153344">
<text x="28" y="37" font-size="22" font-weight="700">How well does one mark transfer to other planes?</text>
<text x="28" y="64" font-size="14">Mean Dice by edit region. Each occupied plane serves once as the input.</text>
<g font-size="13" font-weight="600">
<text x="28" y="98">Region</text><text x="118" y="98">Seeds</text>
<text x="606" y="98" fill="#526682">Copy</text><text x="693" y="98" fill="#006b58">Guided</text>
</g>''']
    for u in (0,.25,.5,.75,1):
        x=200+380*u
        out.append(f'<path d="M{x} 109 V428" stroke="#d3dee0"/><text x="{x}" y="98" font-size="12" text-anchor="middle">{u:g}</text>')
    for i,region in enumerate(regions):
        y=131+i*39+(14 if i==7 else 0)
        rows=[r for r in data if r["region"]==region]
        copy,guided=[mean(float(r["dice"]) for r in rows if r["method"]==m) for m in ("copy","guided")]
        x=200+380*copy;u=200+380*guided
        if region=="E06":out.append('<path d="M28 389 H765" stroke="#adbec1" stroke-dasharray="5 5"/>')
        out.append(f'''<g font-size="14">
<text x="28" y="{y+5}" font-weight="600">{region}{"*" if region=="E06" else ""}</text>
<text x="138" y="{y+5}" text-anchor="middle">{len(rows)//2}</text>
<path d="M{x:.2f} {y} H{u:.2f}" stroke="#a0b1bc" stroke-width="2.5"/>
<circle cx="{x:.2f}" cy="{y}" r="5" fill="white" stroke="#526682" stroke-width="2"/>
<circle cx="{u:.2f}" cy="{y}" r="5" fill="#006b58"/>
<text x="606" y="{y+5}" fill="#526682">{copy:.3f}</text>
<text x="693" y="{y+5}" fill="#006b58" font-weight="650">{guided:.3f}</text></g>''')
    out.append('''<text x="28" y="463" font-size="13">* Only 290 of 459 E06 edits fall inside the available scan. The input planes are excluded from scoring.</text>
<text x="28" y="485" font-size="13">These are repeated trials on proposed corrections. Anatomical correctness remains unverified.</text></g></svg>''')
    return "\n".join(out)+"\n"

if __name__=="__main__":
    root=Path(__file__).parent
    print(make(root/"runs.csv"),end="")
