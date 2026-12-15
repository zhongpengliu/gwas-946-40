#!/usr/bin/env python3
"""Project-local GMAT random_pair helpers (NumPy 1.24+/2.x compatible)."""
from __future__ import annotations

import logging
import sys
import numpy as np

_INT = getattr(np, "int64", int)


def random_pair(num_snp, out_file="random_pair", num_pair=100000, num_each_pair=5000):
    if num_pair > num_snp * (num_snp - 1) / 2:
        logging.error("num_pair exceeds total pairs")
        sys.exit(1)
    if num_pair < num_each_pair:
        logging.error("num_pair must be greater than num_each_pair")
        sys.exit(1)
    res_lst = set()
    while True:
        arr = np.random.randint(num_snp, size=(num_each_pair, 2))
        arr = arr[arr[:, 0] < arr[:, 1], :]
        arr = np.array(arr, dtype=str)
        res_lst.update(set(map(lambda x, y: x + " " + y, arr[:, 0], arr[:, 1])))
        if len(res_lst) >= num_pair:
            break
    res_lst = list(res_lst)[:num_pair]
    np.savetxt(out_file, np.array(res_lst), fmt="%s", header="snp_0 snp_1", comments="")
    return np.loadtxt(out_file, dtype=_INT, skiprows=1)


def random_pairAD(num_snp, out_file="random_pair", num_pair=100000, num_each_pair=5000):
    if num_pair > num_snp * (num_snp - 1):
        logging.error("num_pair exceeds total AD pairs")
        sys.exit(1)
    res_lst = set()
    while True:
        arr = np.random.randint(num_snp, size=(num_each_pair, 2))
        arr = arr[arr[:, 0] != arr[:, 1], :]
        arr = np.array(arr, dtype=str)
        res_lst.update(set(map(lambda x, y: x + " " + y, arr[:, 0], arr[:, 1])))
        if len(res_lst) >= num_pair:
            break
    res_lst = list(res_lst)[:num_pair]
    np.savetxt(out_file, np.array(res_lst), fmt="%s", header="snp_0 snp_1", comments="")
    return np.loadtxt(out_file, dtype=_INT, skiprows=1)
