"""Compare a fresh reconstruction with the eight archived tables and the paper."""
from pathlib import Path
import argparse
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--figures", action="store_true", help="also compare rendered PDFs on the reference platform")
args = parser.parse_args()
counts = dict(runs=185, diagnostics=185, reference_errors=37, swap=8,
              contrasts=144, interactions=1200, net_benefit=144, replay111=15)
tables = {}
for name, n in counts.items():
    def read(folder):
        return pd.read_csv(root / folder / (name + ".csv"))
    ref = read("data")
    actual = read("build")
    assert len(ref) == len(actual) == n, name
    if name == "reference_errors":
        # Compare residuals at the scale of the original quantities.
        scale = pd.read_csv(root.parent / "revision/data/factorial.csv").set_index("scenario")
        assert actual.scenario.equals(ref.scenario)
        for frame in (ref, actual):
            err = frame.set_index("scenario")
            limit = 1e-7 + 1e-9 * scale.loc[err.index, err.columns].abs()
            assert (err.abs() <= limit).all().all()
    else:
        pd.testing.assert_frame_equal(actual, ref, check_exact=False, rtol=1e-10, atol=1e-7)
    tables[name] = actual
    print(name, n, "rows passed")

def bounds(series, digits, low, high):
    assert np.isfinite(series).all()
    ends = (round(float(series.min()), digits), round(float(series.max()), digits))
    assert ends == (low, high), (series.name, ends)

swap = tables["swap"].pivot(index="method", columns="population", values="cases")
bounds(swap.loc["structured"], 2, 92.26, 99.58)
bounds(swap.loc["eligible"], 2, 104.62, 104.62)
bounds(swap.loc["independent"], 2, 107.51, 107.51)
assert round(abs(swap.A.structured - swap.B.structured)/2, 2) == 3.66
t = tables["contrasts"]
all_on = t.query("D == W == G == 1 and herd_off == False")
full = all_on.query("method == 'rollout'").set_index("vaccine").loc[["PCV10-GSK","PCV13","PCV10-SII"]]
assert len(full) == 3
bounds(full.cases_pct, 1, 8.7, 11.5)
bounds(full.deaths_pct, 1, 10.2, 12.8)
bounds(-full.qaly_pct, 1, 7.3, 7.7)
bounds(-full.savings_pct, 1, 3.8, 5.3)
bounds(-full.doses_pct, 2, 18.16, 18.16)
assert full.qaly_ref.round(1).tolist() == [1427.0,1522.7,1605.0]
assert full.qaly_estimate.round(1).tolist() == [1317.3,1405.9,1488.1]
target = t.query("method == 'rollout' and D == W == 1 and G == 0 and herd_off == False")
bounds(target.savings_pct, 1, 0.2, 2.2)
a = target.set_index("vaccine").loc["PCV13"]
b = full.loc["PCV13"]
off = t.query("method == 'rollout' and D == W == 1 and herd_off == True and vaccine == 'PCV13'").iloc[0]
assert [round(-x.qaly_bias,2) for x in [a,b,off]] == [46.71,116.77,108.09]
assert [round(x.savings_pct,2) for x in (a,b)] == [2.24,-3.82]
assert [round(-x.other_savings_bias) for x in (a,b)] == [124770,371586]
assert all(abs(x.vacc_cost_bias + 223480) < 3 for x in (a,b))
assert round(-a.savings_bias/a.qaly_bias) == 2113
assert t.query("method == 'rollout' and D == 0").qaly_pct.abs().max() < .001
simple = all_on[all_on.method.isin(["independent", "eligible"])]
bounds(-simple.qaly_pct, 0, 60, 64)
bounds(-simple.doses_pct, 0, 50, 57)
late = all_on.query("method == 'late'")
assert late.qaly_bias.abs().max() < .001 and late.savings_bias.abs().max() < 3
replay = tables["replay111"]
assert replay[["doses_total_bias","vaccine_costs_bias"]].abs().max().max() < 1e-6
fixed = replay.query("method == 'rollout'")
bounds(fixed.cases_total_bias, 0, 49, 57)
bounds(-fixed.qaly_gain_bias, 0, 14, 19)
bounds(-fixed.savings_bias, 0, 35749, 45131)
print("Reported aggregation results passed")

if args.figures:
    import fitz
    def pixels(path):
        with fitz.open(path) as doc:
            assert len(doc) == 1
            return doc[0].get_pixmap(matrix=fitz.Matrix(2,2)).digest
    for i in range(1,9):
        pdf = Path("figures/PDF") / f"Fig{i}.pdf"
        assert pixels(root / pdf) == pixels(root / "build" / pdf), pdf
        for folder in [root, root / "build"]:
            tags = [e.tag.split("}")[-1] for e in ET.parse(folder / "figures/SVG" / f"Fig{i}.svg").iter()]
            assert "image" not in tags and "text" in tags, pdf
    print("Eight rendered PDFs and vector SVG checks passed")
