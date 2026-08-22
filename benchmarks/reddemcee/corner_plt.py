
import numpy as np
import corner


font = {
    'family': 'serif',
    'weight': 'bold',
    'size': 10,
}


n_para = 8
skipnum = 500000
fname_ch = './c_like_chains/chain7.dat'
print(fname_ch)

chain = np.genfromtxt(fname_ch, skip_header=skipnum, usecols=tuple(range(1, n_para + 1)))
chain = np.asarray(chain)
print('samples, parameters:', chain.shape)

figure = corner.corner(
    chain,
    labels=[
        r'$P$ [d]',
        r'$K$ [m/s]',
        r'$\lambda$ [rad]',
        r'$e\sin\omega$',
        r'$e\cos\omega$',
        r'$\dot{\gamma}$ [m/s/day]',
        r'$\gamma$ [m/s]',
        r'$\sigma_J$ [m/s]',
    ],
    label_kwargs={'fontsize': 14},
    quantiles=[0.16, 0.5, 0.84],
    show_titles=True,
    title_kwargs={'fontsize': 14},
)

figure.savefig('pic_corner.png', dpi=400)
