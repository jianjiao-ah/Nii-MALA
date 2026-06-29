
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
    r"$x_1$",
    r"$x_2$",
    r"$x_3$",
    r"$x_4$",
    r"$x_5$",
    r"$x_6$",
    r"$x_7$",
    r"$x_8$",
    r"$x_9$",
    r"$x_{10}$",
    r"$x_{11}$",
    r"$x_{12}$",
    r"$c_{133}$",
    r"$x_{14}$",
    r"$x_{15}$",
],
        label_kwargs={"fontsize": 14},
        quantiles=[0.16, 0.5, 0.84],
        show_titles=True,
        title_kwargs={"fontsize": 14}, #smooth=True
        ) 

figure.savefig("pic_corner.png", dpi=400)


