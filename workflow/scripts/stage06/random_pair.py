#!/usr/bin/env python3
"""GMAT pair sampling in draw order, independent of Python's string hash seed."""
from __future__ import annotations

import numpy as np


def _sample(num_snp, out_file, num_pair, num_each_pair, ordered):
    total = num_snp * (num_snp - 1) // (1 if ordered else 2)
    if not (0 < num_pair <= total and num_each_pair > 0):
        raise ValueError(f"invalid request for {num_pair} of {total} possible pairs")
    # Keep the first occurrence of each pair. Sorting before truncation biases
    # the last batch toward smaller marker indices.
    pairs = {}
    while len(pairs) < num_pair:
        draws = np.random.randint(num_snp, size=(num_each_pair, 2))
        for i, j in draws.tolist():
            if i != j and (ordered or i < j):
                pairs[i, j] = None
                if len(pairs) == num_pair:
                    break
    result = np.asarray(list(pairs), dtype=np.int64)
    np.savetxt(out_file, result, fmt="%d", header="snp_0 snp_1", comments="")
    return result


def random_pair(num_snp, out_file="random_pair", num_pair=100000, num_each_pair=5000):
    return _sample(num_snp, out_file, num_pair, num_each_pair, ordered=False)


def random_pairAD(num_snp, out_file="random_pair", num_pair=100000, num_each_pair=5000):
    return _sample(num_snp, out_file, num_pair, num_each_pair, ordered=True)
