
import numpy as np
import corner


font = {'family' : 'serif', #monospace
'weight' : 'bold', #bold
'size'   : 10,
}


n_para = 15
ndim = n_para
skipnum = 100000 #00000

fname_ch = "%s%s" % ("./results082900/", "chain3.dat")
#fname_ch = "%s%s" % ("./fake3/", "chain4.dat")
print(fname_ch)
# read chain 
# number of n_para
i_ch_tup = np.genfromtxt(fname_ch, skip_header=skipnum, skip_footer=0000000, usecols=(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14))
#print(i_ch_tup.shape)
#### change to array
i_ch = np.asarray(i_ch_tup)

m = i_ch.shape[0]
n = i_ch.shape[1]
print(m,n)


figure = corner.corner(i_ch,
        labels = [
    r"$x1$",
    r"$x2$",
    r"$x3$",
    r"$x4$",
    r"$x5$",
    r"$x6$",
    r"$x7$",
    r"$x8$",
    r"$x9$",
    r"$x10$",
    r"$x11$",
    r"$x12$",
    r"$c133$",
    r"$x14$",
    r"$x15$",
            ],
        label_kwargs={"fontsize": 14},
        quantiles=[0.16, 0.5, 0.84],
        show_titles=True,
        title_kwargs={"fontsize": 14}, #smooth=True
        ) 

figure.savefig("pic_corner.png", dpi=400)


