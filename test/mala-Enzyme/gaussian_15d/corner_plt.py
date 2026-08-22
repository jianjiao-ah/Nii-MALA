import numpy as np
import corner


font = {
    "family": "serif",
    "weight": "bold",
    "size": 10,
}


n_para = 5
ndim = n_para
skipnum = 100000

fname_ch = "./results082900/chain3.dat"
print(fname_ch)

# Read only the first five parameters; all other plotting settings are kept
# identical to the original 15-dimensional corner plot.
i_ch_tup = np.genfromtxt(
    fname_ch,
    skip_header=skipnum,
    skip_footer=0,
    usecols=(0, 1, 2, 3, 4),
)
i_ch = np.asarray(i_ch_tup)

m = i_ch.shape[0]
n = i_ch.shape[1]
print(m, n)

figure = corner.corner(
    i_ch,
    labels=[
        r"$x_1$",
        r"$x_2$",
        r"$x_3$",
        r"$x_4$",
        r"$x_5$",
    ],
    label_kwargs={"fontsize": 14},
    quantiles=[0.16, 0.5, 0.84],
    show_titles=True,
    title_kwargs={"fontsize": 14},
)

figure.savefig("pic_corner_5d.png", dpi=400)
