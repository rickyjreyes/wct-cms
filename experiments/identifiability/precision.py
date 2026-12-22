"""Compare the same input events across NumPy dispatch configurations."""

import numpy as np
import matplotlib.pyplot as plt
from run import OUT, LABELS, BASE, save, make_histogram, background, W, PHI

rows = []
for label in LABELS:
    default = np.load(f"/tmp/cms_{label}.npy")
    alternate = np.load(f"/tmp/cms_{label}_avx2.npy")
    np.testing.assert_array_equal(
        default, np.load(BASE / f"{label}_masses.npz")["masses"]
    )
    rows.append(
        [
            label,
            len(default),
            int((default != alternate).sum()),
            abs(default - alternate).max(),
        ]
    )
save("dispatch", "label pairs changed max_abs_GeV", rows)
y, _, m = make_histogram(default, 2, 120, 350, True)
mask = (
    np.genfromtxt(BASE / "G2/spectrum.csv", delimiter=",", names=True)["analysis_mask"]
    > 0
)
b = background(m, y)
t = np.cos(W * np.log(m) - PHI)
means = np.load(BASE.parent / "attacks/background_means.npz")
fig, ax = plt.subplots(figsize=(10, 4), layout="constrained")
for values, name in [
    ((y - b) / np.sqrt(b), "G2 residual"),
    (np.polyval(np.polyfit(t[mask], ((y - b) / np.sqrt(b))[mask], 1), t), "Locked fit"),
    ((means["G2__pspline_16_0.1"] - b) / np.sqrt(b), "Smooth alternative minus D7"),
]:
    ax.plot(
        m,
        np.where(mask, values, np.nan),
        label=name,
        lw=0.8 if name == "G2 residual" else 2,
    )
ax.set(
    xscale="log",
    xlabel="Dimuon mass (GeV)",
    ylabel="Pearson units",
    title="G2   |   Structure relative to the degree-7 background",
)
ax.legend(ncol=3, fontsize=8)
fig.savefig(OUT / "comparison.png", dpi=155)
