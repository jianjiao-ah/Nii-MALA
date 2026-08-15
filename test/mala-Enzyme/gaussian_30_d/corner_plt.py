
import numpy as np
import corner
import matplotlib.pyplot as plt


font = {'family' : 'serif', #monospace
'weight' : 'bold', #bold
'size'   : 10,
}


n_para = 30
ndim = n_para
skipnum = 100000 #00000

fname_ch = "%s%s" % ("./results082900/", "chain3.dat")
#fname_ch = "%s%s" % ("./fake3/", "chain4.dat")
print(fname_ch)
# read chain 
# number of n_para
i_ch_tup = np.genfromtxt(
    fname_ch,
    skip_header=skipnum,
    skip_footer=0,
    usecols=tuple(range(n_para)),
)
#print(i_ch_tup.shape)
#### change to array
i_ch = np.atleast_2d(np.asarray(i_ch_tup))

if i_ch.size == 0 or i_ch.shape[1] != n_para:
    raise ValueError(
        f"Expected samples with {n_para} parameter columns after skipping "
        f"{skipnum} rows, got shape {i_ch.shape}."
    )

max_plot_samples = 50000
if i_ch.shape[0] > max_plot_samples:
    stride = int(np.ceil(i_ch.shape[0] / max_plot_samples))
    i_ch = i_ch[::stride][:max_plot_samples]
    print(f"Using {i_ch.shape[0]} evenly spaced samples for plotting.")

m = i_ch.shape[0]
n = i_ch.shape[1]
print(m,n)


figure = plt.figure(figsize=(24, 24))
figure = corner.corner(i_ch,
        fig=figure,
        labels=[rf"$x_{{{i}}}$" for i in range(1, n_para + 1)],
        label_kwargs={"fontsize": 7},
        quantiles=[0.16, 0.5, 0.84],
        show_titles=True,
        title_kwargs={"fontsize": 7},
        max_n_ticks=3,
        )

figure.savefig("pic_corner.png", dpi=240, bbox_inches="tight")


