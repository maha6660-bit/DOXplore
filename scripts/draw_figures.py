"""Recreate the four repository PNGs from the results of run_all.py.

All plotted measurements and memberships are read from CSV. Text in the
interpretation panel of Figure 3 is the report authors' interpretation.
Use python3 -B run_all.py --figures after installing requirements.txt.
"""

from PIL import Image
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor as C
from reportlab.pdfbase.pdfmetrics import stringWidth
import pypdfium2 as pdfium
from io import BytesIO
import csv

root = Path(__file__).resolve().parents[1]
base = root / "results" / "figures"
base.mkdir(exist_ok=True, parents=True)


def read_rows(path, as_dict=False):
    with (root / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f) if as_dict else csv.reader(f))


def check_csv(name):
    return read_rows("figure_checks/results/" + name + ".csv", True)


def number_text(s):
    return (" ".join(s) if s and set(s) <= {"+", "-"} else s).replace("-", "−")


W = 612
navy = "#12344A"
teal = "#006961"
ink = "#163446"
mid = "#395B6C"
amber = "#984517"
soft = "#EEF4F7"
blue = "#DCEAF3"
green = "#E0F2ED"
apricot = "#FCE8D7"
line = "#BCD1DC"
white = "#FFFFFF"


def setup(h):
    global g, H, io
    H = h
    io = BytesIO()
    g = Canvas(io, pagesize=(W, H), invariant=1)
    g.setAuthor("DOXplore")


def rect(x, y, w, h, clr):
    g.setFillColor(C(clr))
    g.rect(x, H - y - h, w, h, stroke=0, fill=1)


def txt(x, y, s, z=12, c=ink, b=0, align=0, limit=613):
    font = "Helvetica-Bold" if b else "Helvetica"
    w = stringWidth(s, font, z)
    x -= align * w
    assert w <= limit + 0.5 and x >= -0.1 and x + w <= W + 0.1 and y <= H - 1, (s, w, x, y, limit)
    g.setFont(font, z)
    g.setFillColor(C(c))
    g.drawString(x, H - y, s)


def title(s):
    txt(2, 17, s, 16, navy, 1)


def rule(y):
    rect(0, y, 612, 0.75, line)


def done(i):
    g.showPage()
    g.save()
    doc = pdfium.PdfDocument(io.getvalue())
    doc[0].render(scale=4).to_pil().convert("RGB").save(base / f"Figure_{i}.png", dpi=(300, 300))
    doc.close()
    with (
        Image.open(base / f"Figure_{i}.png") as recreated,
        Image.open(root / "figures" / f"Figure_{i}.png") as ref,
    ):
        identical = (
            recreated.size == ref.size
            and recreated.convert("RGB").tobytes() == ref.convert("RGB").tobytes()
        )
        if not identical:
            raise ValueError(
                f"Repository plot {i} differs from the reference pixels. Check the rendering environment and compare the output CSVs."
            )
        print(f"Repository plot {i}: all pixels match the archived PNG.")


def rows(data, y, dh, edges, align, sz=12):
    for i, row in enumerate(data):
        fill = navy if i == 0 else soft if i % 2 else white
        rect(0, y, W, dh, fill)
        for j, val in enumerate(row):
            w = edges[j + 1] - edges[j]
            a = align[j]
            x = edges[j] + (w - 14) * a + 7
            txt(
                x,
                y + dh / 2 + sz * 0.33,
                val,
                sz,
                white if not i else navy if j == 0 else ink,
                (i == 0 or j == 0),
                a,
                w - 13,
            )
        y += dh
    rule(y)
    return y


setup(383)
title("Selected properties of doxorubicin and its derivatives")
r1 = read_rows("results/figure1_values.csv")
for row in r1[1:]:
    row[2:] = [number_text(s) for s in row[2:]]
y = rows(r1, 28, 21.5, [0, 210, 343, 431, 521, 612], [0, 0, 0.5, 0.5, 0.5], 12.6)
txt(
    2,
    y + 19,
    "Log S uses mol/L. The + and − symbols are the original ADMETlab categories.",
    12,
    mid,
)
done(1)
setup(349)
title("Agreement across the 13 selected endpoints")
A = "Same negative"
B = "Same positive"
D = "Disagree"
r2 = [["Endpoint", "Tools", "DOX", "DOX-1", "DOX-2"]]
votes = [v for v in check_csv("figure2_detail") if v["hERG rule"] == "I or II"]
for offset in range(0, len(votes), 3):
    batch = votes[offset : offset + 3]
    label = (
        batch[0]["Endpoint"]
        .replace("BBB penetration", "Brain penetration")
        .replace("P-glycoprotein", "P-gp")
    )
    tools = sum(bool(batch[0][field]) for field in ["SwissADME", "pkCSM", "ADMETlab"])
    r2.append(
        [label, str(tools)]
        + [{"Split": D, "Yes": B, "No": A}[v["Unanimous outcome"]] for v in batch]
    )
a = [0, 191, 243, 366, 489, 612]
for i, row in enumerate(r2):
    y = 27 + i * 20.5
    rect(0, y, W, 20, navy if i == 0 else soft)
    for j, s in enumerate(row):
        ww = a[j + 1] - a[j]
        if j >= 2 and i:
            rect(a[j] + 0.5, y, ww - 1, 20, {A: blue, B: green, D: apricot}[s])
        txt(
            a[j] + (ww / 2 if j else 7),
            y + 14.4,
            s,
            12.2,
            white if not i else (amber if s == D else teal if s == B else navy),
            not i or not j,
            0.5 if j else 0,
            ww - 8,
        )
rect(0, 27 + 10 * 20.5 - 1, W, 1.2, navy)
totals = [r for r in check_csv("figure2_counts") if r["hERG rule"] == "I or II"]
for (x, colour, align), row in zip([(2, teal, 0), (219, amber, 0), (608, navy, 1)], totals):
    txt(
        x,
        332,
        f"{row['Group']}     {row['Agreements']} of {row['Comparisons']}",
        13,
        colour,
        1,
        align,
    )
done(2)
setup(263)
title("The experimental comparison depends on the endpoint")
txt(2, 42, "A    Published 72-hour MTS results", 13.1, teal, 1)
r3 = read_rows("results/figure3_values.csv")
y = rows(r3, 51, 22, [0, 285, 394, 503, 612], [0, 0.5, 0.5, 0.5], 12.6)
txt(
    2,
    y + 17,
    "A greater-than sign marks a lower bound. The indices are reported values.",
    11.7,
    mid,
)
txt(2, 183, "B    What each comparison can tell us", 13.1, teal, 1)
for i, (k, s) in enumerate(
    [
        (
            "Mitochondrial potential",
            "Cell lines and doses differed. Only a qualitative comparison is possible.",
        ),
        ("DNA damage", "The comet assay and the bacterial Ames test measure different effects."),
        ("Selectivity", "HEK293 cytotoxicity cannot estimate the fibroblast / MCF-7 ratio."),
    ]
):
    y = 193 + i * 22
    rect(0, y, 612, 21, soft if i != 1 else white)
    txt(6, y + 14.7, k, 12, navy, 1, 0, 158)
    txt(166, y + 14.7, s, 12, ink, 0, 0, 444)
done(3)
setup(301)
counts = [r for r in check_csv("figure4_counts") if r["Swiss scope"] == "Full S10"]
shared = counts[-1]["Symbols"].replace(" | ", ", ")
title(f"{shared} appeared in all three DOX-2 target lists")
txt(2, 41, "A    Shared targets before manual filtering", 13, teal, 1)
r4 = [["Lists compared", "Count", "Shared targets"]]
for row in counts:
    # The ten names on the first row wrap over two lines in the article.
    names = row["Symbols"].split(" | ")
    if row["Comparison"] == "Swiss and OriGene":
        # Shared proteins in the order of their SwissTargetPrediction positions.
        rank = {
            r["Symbol"]: int(r["S10 row"]) for r in check_csv("figure4_origene") if r["S10 row"]
        }
        names.sort(key=rank.__getitem__)
    if row["Comparison"] == "Swiss and PPB2":
        names.sort()
        r4.append([row["Comparison"], row["Count"], ", ".join(names[:6]) + ","])
        r4.append(["", "", ", ".join(names[6:])])
    else:
        r4.append(
            [
                row["Comparison"].replace("All three", "All three lists"),
                row["Count"],
                ", ".join(names),
            ]
        )
for i, row in enumerate(r4):
    y = 50 + i * 21
    rect(0, y, W, 21, navy if i == 0 else green if i == 5 else soft if i in [1, 2, 4] else white)
    for j, s in enumerate(row):
        txt(
            [7, 186, 229][j],
            y + 14.7,
            s,
            12.2,
            white if not i else teal if i == 5 else navy,
            i in [0, 5] or j == 1,
            0.5 if j == 1 else 0,
            [150, 62, 378][j],
        )
txt(2, 199, "B    Topoisomerases in the full SwissTargetPrediction list", 13, teal, 1)
topo = read_rows("figure_checks/results/topoisomerases.csv")
rows(topo, 209, 21, [0, 122, 296, 455, 612], [0, 0, 0.5, 0.5], 12.3)
txt(
    2,
    292,
    "The shortlist omitted both isoforms. List overlap does not establish binding.",
    11.7,
    mid,
)
done(4)
