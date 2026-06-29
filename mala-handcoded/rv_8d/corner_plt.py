import numpy as np
import matplotlib
matplotlib.use("Agg")
import corner


font = {
    "family": "serif",
    "weight": "bold",
    "size": 10,
}


n_para = 8
burn_iter = 1000000
thin = 1
fname_ch = "./rv_chains/chain7.dat"


def load_chain_after_burn(path, burn_iter, thin, n_para):
    rows = []
    kept = 0
    first_iter = None
    last_iter = None
    with open(path, "r", encoding="utf-8") as fp:
        for line in fp:
            parts = line.split()
            if len(parts) < n_para + 3:
                continue
            try:
                it = int(float(parts[n_para + 1]))
                vals = [float(x) for x in parts[:n_para]]
            except ValueError:
                continue
            if it < burn_iter:
                continue
            if kept % thin == 0:
                rows.append(vals)
                if first_iter is None:
                    first_iter = it
                last_iter = it
            kept += 1
    if not rows:
        raise ValueError(f"No samples after burn_iter={burn_iter}; chain may be shorter than burn-in.")
    return np.asarray(rows, dtype=float), first_iter, last_iter, kept


chain, first_iter, last_iter, n_after_burn = load_chain_after_burn(fname_ch, burn_iter, thin, n_para)
print("iteration range:", int(first_iter), int(last_iter))
print("samples after burn before thinning:", n_after_burn)
print("samples used, parameters:", chain.shape)

figure = corner.corner(
    chain,
    labels=[
        r"$P$ [d]",
        r"$K$ [m/s]",
        r"$\lambda$ [rad]",
        r"$h=\sqrt{e}\sin\omega$",
        r"$k=\sqrt{e}\cos\omega$",
        r"$\dot{\gamma}$ [m/s/day]",
        r"$\gamma$ [m/s]",
        r"$\sigma_J$ [m/s]",
    ],
    label_kwargs={"fontsize": 14},
    quantiles=[0.16, 0.5, 0.84],
    show_titles=True,
    title_kwargs={"fontsize": 14},
)

figure.savefig("pic_corner_51peg_4x16_day.png", dpi=400)
