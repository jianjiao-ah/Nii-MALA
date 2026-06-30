#!/usr/bin/env python3
from pathlib import Path
import h5py
from rv8_model import PRIOR_MIN, PRIOR_MAX, BETAS_HOT_TO_COLD

HERE = Path(__file__).resolve().parent
H5 = HERE / 'ptemcee_rv8_output' / 'ptemcee_rv8_chain.h5'


def main():
    print('prior_min', PRIOR_MIN.tolist())
    print('prior_max', PRIOR_MAX.tolist())
    if H5.exists():
        with h5py.File(H5, 'r') as h5:
            print('h5_chain_shape_cold_to_hot', h5['chain_cold_to_hot'].shape)
            print('h5_betas_cold_to_hot', h5.attrs['betas_cold_to_hot'].tolist())
            print('expected_export_hot_to_cold', BETAS_HOT_TO_COLD.tolist())
            print('acceptance_fraction_shape', h5['acceptance_fraction'].shape)
            print('tswap_acceptance_fraction', h5['tswap_acceptance_fraction'][:].tolist())


if __name__ == '__main__':
    main()
