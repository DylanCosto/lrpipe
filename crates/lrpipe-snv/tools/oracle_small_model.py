#!/usr/bin/env python3
"""Probabilities of a network like DeepVariant's small model, from JAX on the CPU.

Usage: KERAS_BACKEND=jax CUDA_VISIBLE_DEVICES=-1 python3 oracle_small_model.py OUTPUT

Needs what DeepVariant 1.10.0's image has: Keras 3.12.1 and JAX 0.4.35. The weights and the rows
are those of the tests in `crates/snv-infer/src/cpu/small.rs`, which hold the Rust network to the
output (`tests/data/jax_small_model.f32`) bit for bit. How JAX splits its sums depends on the rows
of a batch and on the machine's cores; the data was written with 24.
"""
import sys

import keras
import numpy as np

BATCHES = [1, 2, 5, 6, 48, 49, 50, 73, 97, 128]


def scatter(n, seed):
    """`n` integers below 2^32, as if at random."""
    x = np.arange(n, dtype=np.uint64) + (seed << 24)
    x = x * 2654435761 % 2**32
    x ^= x >> 15
    x = x * 2246822519 % 2**32
    return x ^ x >> 13


def centred(n, seed, scale):
    """`n` values between -scale and scale."""
    return ((scatter(n, seed) / 2**31 - 1) * scale).astype(np.float32)


def main():
    layers = [keras.layers.Dense(750, activation="relu"), keras.layers.Dense(750, activation="relu"),
              keras.layers.Dense(3, activation="softmax")]
    model = keras.Sequential([keras.Input((106,)), *layers])
    sizes = [(106, 750, 0.01), (750, 750, 0.1), (750, 3, 0.1)]
    for seed, (layer, (inputs, outputs, scale)) in enumerate(zip(layers, sizes)):
        kernel = centred(inputs * outputs, seed, scale).reshape(inputs, outputs)
        layer.set_weights([kernel, centred(outputs, seed + 10, scale)])
    values = scatter(max(BATCHES) * 106, 20).astype(np.int64)
    rows = np.where(values % 3 == 0, values % 101, 0).reshape(-1, 106)
    out = [model.predict(rows[:n], batch_size=128, verbose=0) for n in BATCHES]
    with open(sys.argv[1], "wb") as f:
        f.write(np.concatenate(out).astype("<f4").tobytes())


if __name__ == "__main__":
    main()
