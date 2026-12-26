#!/usr/bin/env python3
"""Writes the multigroup cross-section files of the dog-leg (OpenSn text format).

usage: make_xs.py G [G ...]

For G groups, writes inputs/xs/dog_leg_G<G>_block<b>.cxs for the three blocks. The total
cross section of group g is that of the one-group problem (0.1, 1e-4 and 0.1 /cm in blocks
1, 2 and 3) times factor(g, G) = 2^(2 g / (G - 1) - 1): it goes from one half to twice
the one-group value. There is no scattering.
"""

import argparse
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SIGMA_T = {1: 0.1, 2: 1.0e-4, 3: 0.1}


def factor(group, num_groups):
    return 2.0 ** (2.0 * group / (num_groups - 1) - 1.0) if num_groups > 1 else 1.0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("groups", type=int, nargs="+")
    args = parser.parse_args()
    folder = os.path.join(REPO, "inputs", "xs")
    os.makedirs(folder, exist_ok=True)
    for num_groups in args.groups:
        for block, sigma_t in SIGMA_T.items():
            path = os.path.join(folder, f"dog_leg_G{num_groups}_block{block}.cxs")
            with open(path, "w") as file:
                file.write(f"# Written by scripts/make_xs.py {num_groups}. Do not edit.\n")
                file.write(f"NUM_GROUPS {num_groups}\nNUM_MOMENTS 1\n\nSIGMA_T_BEGIN\n")
                for group in range(num_groups):
                    file.write(f"{group} {sigma_t * factor(group, num_groups)!r}\n")
                file.write("SIGMA_T_END\n\nTRANSFER_MOMENTS_BEGIN\n")
                for group in range(num_groups):
                    file.write(f"M_GFROM_GTO_VAL 0 {group} {group} 0.0\n")
                file.write("TRANSFER_MOMENTS_END\n")
            print("wrote", path)


if __name__ == "__main__":
    main()
