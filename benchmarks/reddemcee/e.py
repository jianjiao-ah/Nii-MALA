import os
import numpy as np

fname_ch = "./rv_chains/chain7.dat"
skipnum = 10000

if not os.path.exists(fname_ch):
    raise FileNotFoundError(f"Cannot find chain file: {fname_ch}")

hk = np.loadtxt(
    fname_ch,
    skiprows=skipnum,
    usecols=(4, 5)
)

# 防止只有一行数据时报错
hk = np.atleast_2d(hk)

h = hk[:, 0]
k = hk[:, 1]

e = h**2 + k**2

e = e[np.isfinite(e)]
e = e[(e >= 0.0) & (e < 1.0)]

if len(e) == 0:
    raise ValueError(
        "No valid eccentricity samples after filtering; "
        "check usecols, skiprows, and the e < 1 condition."
    )

e16, e50, e84 = np.percentile(e, [16, 50, 84])

e_minus = e50 - e16
e_plus = e84 - e50

print("samples used:", len(e))
print("e16 =", e16)
print("e50 =", e50)
print("e84 =", e84)

print("LaTeX format, 4 decimals:")
print(rf"\({e50:.4f}^{{+{e_plus:.4f}}}_{{-{e_minus:.4f}}}\)")

print("LaTeX format, 5 significant digits:")
print(rf"\({e50:.5g}^{{+{e_plus:.5g}}}_{{-{e_minus:.5g}}}\)")
