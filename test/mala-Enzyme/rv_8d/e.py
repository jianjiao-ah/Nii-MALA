import numpy as np

# Input file
fname_ch = "./rv_chains/chain7.dat"

# Number of burn-in rows
skipnum = 600000

# Chain file column order:
# 0: P
# 1: K
# 2: lambda
# 3: h = sqrt(e) sin omega
# 4: k = sqrt(e) cos omega
# 5: gamma_dot
# 6: gamma
# 7: sigma_J
# 8: logL
# 9: iteration
# 10: beta/rank

# Read only the h and k columns
hk = np.loadtxt(
    fname_ch,
    skiprows=skipnum,
    usecols=(3, 4)
)

h = hk[:, 0]
k = hk[:, 1]

# Compute eccentricity
e = h**2 + k**2

# Remove invalid values
e = e[np.isfinite(e)]
e = e[(e >= 0.0) & (e < 1.0)]

# Compute the 16%, 50%, and 84% percentiles
e16, e50, e84 = np.percentile(e, [16, 50, 84])

e_minus = e50 - e16
e_plus = e84 - e50

print("samples used:", len(e))
print("e16 =", e16)
print("e50 =", e50)
print("e84 =", e84)

print("LaTeX format:")
print(
    rf"\({e50:.4f}^{{+{e_plus:.4f}}}_{{-{e_minus:.4f}}}\)"
)
