"""Check fresh outputs against the paper's archived results."""
from pathlib import Path
import pandas as pd
from PIL import Image
root = Path(__file__).resolve().parent
out = root / "all_results"
for name in ("audit", "summary", "pac", "assignments", "balanced_summary", "thresholds"):
    baseline = pd.read_csv(root / "expected" / (name + ".csv"))
    actual = pd.read_csv(out / (name + ".csv"))
    pd.testing.assert_frame_equal(actual, baseline, check_like=True, check_exact=False,
                                  rtol=1e-7, atol=1e-9, check_dtype=False)
    print(name, len(actual), "rows checked")
for name in ("fig1_heatmaps", "fig2_sensitivity", "fig3_variance", "fig4_lineage"):
    with Image.open(out / (name + ".png")) as image:
        image.verify()
print("All reference checks passed.")
