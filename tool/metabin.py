#!/usr/bin/env python3
import argparse
import csv
import math
import os
import random
from collections import defaultdict

import numpy as np
from scipy.spatial import cKDTree


K = 4
MIN_LEN = 1500


def build_kmer_tables():
    code_of = np.full(256, -1, dtype=np.int16)
    for b, v in ((b"A", 0), (b"C", 1), (b"G", 2), (b"T", 3),
                 (b"a", 0), (b"c", 1), (b"g", 2), (b"t", 3)):
        code_of[b[0]] = v
    comp = np.array([3, 2, 1, 0], dtype=np.int16)
    canon_to_col = {}
    col_of = np.empty(1 << (2 * K), dtype=np.int16)
    for x in range(1 << (2 * K)):
        y = x
        rc = 0
        for _ in range(K):
            rc = (rc << 2) | int(comp[y & 3])
            y >>= 2
        c = min(x, rc)
        if c not in canon_to_col:
            canon_to_col[c] = len(canon_to_col)
        col_of[x] = canon_to_col[c]
    return code_of, col_of, len(canon_to_col)


CODE_OF, KMER_COL, N_KMERS = build_kmer_tables()


def read_depth(path):
    names = []
    lengths = []
    cov = []
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        mean_cols = list(range(3, len(header), 2))
        for row in reader:
            if not row:
                continue
            names.append(row[0])
            lengths.append(int(float(row[1])))
            vals = []
            for i in mean_cols:
                try:
                    x = float(row[i])
                except (IndexError, ValueError):
                    x = 0.0
                vals.append(max(0.0, x))
            cov.append(vals)
    return names, np.asarray(lengths, dtype=np.int64), np.asarray(cov, dtype=np.float32)


def add_sequence_counts(seq, row):
    if len(seq) < K:
        return
    vals = CODE_OF[np.frombuffer(seq, dtype=np.uint8)]
    ok = vals >= 0
    valid = ok[:-3] & ok[1:-2] & ok[2:-1] & ok[3:]
    if not bool(valid.any()):
        return
    vals = vals.astype(np.int16, copy=False)
    codes = (vals[:-3] << 6) | (vals[1:-2] << 4) | (vals[2:-1] << 2) | vals[3:]
    row += np.bincount(KMER_COL[codes[valid]], minlength=N_KMERS).astype(np.float32)


def read_tnf(path, name_to_idx, n):
    counts = np.zeros((n, N_KMERS), dtype=np.float32)
    cur = None
    chunks = []

    def flush():
        if cur is not None and chunks:
            add_sequence_counts(b"".join(chunks), counts[cur])

    with open(path, "rb") as fh:
        for raw in fh:
            if raw.startswith(b">"):
                flush()
                name = raw[1:].split(None, 1)[0].decode("utf-8", "replace")
                cur = name_to_idx.get(name)
                chunks = []
            elif cur is not None:
                chunks.append(raw.strip())
    flush()
    return counts


def zscore(x, weights=None):
    x = np.asarray(x, dtype=np.float32)
    if x.shape[0] == 0:
        return x
    if weights is None:
        mu = x.mean(axis=0)
        sd = x.std(axis=0)
    else:
        w = weights.astype(np.float64)
        w = w / max(1e-30, float(w.sum()))
        mu = (x.astype(np.float64) * w[:, None]).sum(axis=0)
        var = ((x.astype(np.float64) - mu) ** 2 * w[:, None]).sum(axis=0)
        sd = np.sqrt(var)
    sd = np.where(sd < 1e-6, 1.0, sd)
    return ((x - mu) / sd).astype(np.float32)


def make_features(lengths, cov, counts, mask):
    lens = lengths[mask].astype(np.float64)
    weights = np.sqrt(np.maximum(lens, 1.0))
    cc = cov[mask].astype(np.float32)
    sample_med = np.median(cc[cc.sum(axis=1) > 1e-6], axis=0)
    sample_med = np.where(sample_med > 1e-6, sample_med, 1.0)
    cc = cc / sample_med[None, :]
    log_cov = np.log1p(cc)
    cov_z = zscore(log_cov)

    row_sum = cc.sum(axis=1, keepdims=True)
    prof = np.log((cc + 0.25) / (row_sum + 0.25 * cc.shape[1]))
    prof = prof - prof.mean(axis=1, keepdims=True)
    prof_z = zscore(prof)

    total = np.log1p(row_sum[:, 0])
    total_z = zscore(total[:, None])[:, 0]

    kc = counts[mask]
    denom = kc.sum(axis=1, keepdims=True)
    freq = (kc + 0.5) / (denom + 0.5 * kc.shape[1])
    tnf = np.sqrt(freq, dtype=np.float32)
    tnf_z = zscore(tnf, lens)
    if tnf_z.shape[0] < 10_000:
        tnf_red = tnf_z
    else:
        n_comp = max(2, min(80, tnf_z.shape[0] - 1, tnf_z.shape[1]))
        centered = tnf_z.astype(np.float64)
        centered -= np.average(centered, axis=0, weights=weights)
        covar = centered.T @ (centered * (weights / max(1e-9, float(weights.sum())))[:, None])
        vals, vecs = np.linalg.eigh(covar)
        tnf_red = centered @ vecs[:, np.argsort(vals)[-n_comp:]]
        tnf_red = zscore(tnf_red, lens)

    return np.hstack([
        2.2 * prof_z,
        1.2 * cov_z,
        0.7 * total_z[:, None],
        0.9 * tnf_red,
    ]).astype(np.float32)


def nearest_centers(x, centers, workers):
    tree = cKDTree(centers)
    dist, labels = tree.query(x, k=1, workers=max(1, int(workers)))
    return labels.astype(np.int32), (dist * dist).astype(np.float32)


def weighted_kmeans(x, weights, k, rng, threads, rounds=35):
    n, d = x.shape
    k = max(1, min(k, n))
    sample_n = min(n, max(4096, 32 * k))
    if sample_n < n:
        gen = np.random.default_rng(rng.randrange(2**32))
        prob = weights.astype(np.float64)
        prob /= prob.sum()
        sample = gen.choice(n, size=sample_n, replace=False, p=prob)
        sx = x[sample]
        sw = weights[sample]
    else:
        sx = x
        sw = weights
    centers = np.empty((k, d), dtype=np.float32)
    first = rng.randrange(sample_n)
    centers[0] = sx[first]
    dist = np.sum((sx - centers[0]) ** 2, axis=1) * np.sqrt(sw)
    for i in range(1, k):
        s = float(dist.sum())
        if not math.isfinite(s) or s <= 0:
            centers[i] = sx[rng.randrange(sample_n)]
        else:
            centers[i] = sx[int(np.searchsorted(np.cumsum(dist), rng.random() * s))]
        nd = np.sum((sx - centers[i]) ** 2, axis=1) * np.sqrt(sw)
        dist = np.minimum(dist, nd)

    labels = np.zeros(sample_n, dtype=np.int32)
    for _ in range(rounds):
        labels, best = nearest_centers(sx, centers, threads)
        sums = np.zeros((k, d), dtype=np.float64)
        wsum = np.zeros(k, dtype=np.float64)
        np.add.at(sums, labels, sx * sw[:, None])
        np.add.at(wsum, labels, sw)
        empty = np.where(wsum == 0)[0]
        for e in empty:
            j = int(np.argmax(best))
            labels[j] = e
            best[j] = 0
        if len(empty):
            sums[:] = 0
            wsum[:] = 0
            np.add.at(sums, labels, sx * sw[:, None])
            np.add.at(wsum, labels, sw)
        centers = (sums / np.maximum(wsum[:, None], 1e-9)).astype(np.float32)
    labels, _ = nearest_centers(x, centers, threads)
    return labels, centers


def merge_clusters(x, labels, weights, lengths, cov_dim, min_bp):
    labels = labels.copy()
    for _ in range(3):
        uniq, inv = np.unique(labels, return_inverse=True)
        k = len(uniq)
        sums = np.zeros((k, x.shape[1]), dtype=np.float64)
        wsum = np.zeros(k, dtype=np.float64)
        bp = np.zeros(k, dtype=np.int64)
        np.add.at(sums, inv, x * weights[:, None])
        np.add.at(wsum, inv, weights)
        np.add.at(bp, inv, lengths)
        cent = (sums / np.maximum(wsum[:, None], 1e-9)).astype(np.float32)
        tree = cKDTree(cent[:, :cov_dim])
        parent = np.arange(k, dtype=np.int32)

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = int(parent[a])
            return a

        def union(a, b):
            a, b = find(a), find(b)
            if a != b:
                parent[max(a, b)] = min(a, b)

        near = tree.query_pairs(r=1.7)
        for a, b in near:
            cov_d = float(np.linalg.norm(cent[a, :cov_dim] - cent[b, :cov_dim]))
            tnf_d = float(np.linalg.norm(cent[a, cov_dim:] - cent[b, cov_dim:]))
            small = min(bp[a], bp[b]) < min_bp
            if (cov_d < 0.55 and tnf_d < 4.2) or (small and tnf_d < 7.0):
                union(a, b)
        new = np.array([find(int(v)) for v in inv], dtype=np.int32)
        if np.array_equal(new, inv):
            break
        labels = new
    _, compact = np.unique(labels, return_inverse=True)
    return compact.astype(np.int32)


def split_outliers(x, labels, weights):
    out = np.full(labels.shape[0], -1, dtype=np.int32)
    nxt = 0
    for lab in np.unique(labels):
        idx = np.where(labels == lab)[0]
        if len(idx) < 4:
            out[idx] = nxt
            nxt += 1
            continue
        xx = x[idx]
        ww = weights[idx]
        c = np.average(xx, axis=0, weights=ww)
        d = np.sqrt(((xx - c) ** 2).sum(axis=1))
        med = float(np.median(d))
        mad = float(np.median(np.abs(d - med))) + 1e-6
        keep = d <= med + 4.5 * mad
        out[idx[keep]] = nxt
        nxt += 1
        for j in idx[~keep]:
            out[j] = nxt
            nxt += 1
    return out


def cluster(lengths, cov, counts, threads):
    mask = (lengths >= MIN_LEN) & (cov.sum(axis=1) > 0) & (counts.sum(axis=1) > 0)
    idx = np.where(mask)[0]
    if len(idx) == 0:
        return {}
    x = make_features(lengths, cov, counts, mask)
    bp = lengths[mask]
    weights = np.sqrt(np.maximum(bp, 1)).astype(np.float32)
    total_bp = int(bp.sum())
    seed = int((total_bp ^ (len(idx) * 1000003)) & 0xFFFFFFFF)
    rng = random.Random(seed)

    if total_bp < 30_000_000:
        k = max(2, int(round(math.sqrt(len(idx)))))
    else:
        k = max(18, int(round(total_bp / 6_000_000)))
    k = min(len(idx), min(800, k))
    labels, _ = weighted_kmeans(x, weights, k, rng, threads)
    cov_dim = cov.shape[1] * 2 + 1
    labels = merge_clusters(x, labels, weights, bp, cov_dim, min_bp=1_000_000)
    labels = split_outliers(x, labels, weights)

    bins = defaultdict(list)
    for global_idx, lab in zip(idx, labels):
        bins[int(lab)].append(int(global_idx))

    out = {}
    next_id = 1
    for _, members in sorted(bins.items(), key=lambda kv: -sum(int(lengths[i]) for i in kv[1])):
        if sum(int(lengths[i]) for i in members) < 80_000:
            continue
        name = f"bin_{next_id:05d}"
        next_id += 1
        for i in members:
            out[i] = name
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("contigs")
    ap.add_argument("depth")
    ap.add_argument("bams")
    ap.add_argument("out")
    ap.add_argument("threads", type=int)
    args = ap.parse_args()

    names, lengths, cov = read_depth(args.depth)
    name_to_idx = {n: i for i, n in enumerate(names)}
    counts = read_tnf(args.contigs, name_to_idx, len(names))
    pred = cluster(lengths, cov, counts, args.threads)
    if not pred and len(names):
        pred[int(np.argmax(lengths))] = "bin_00001"

    tmp = args.out + ".tmp." + str(os.getpid())
    out_dir = os.path.dirname(os.path.abspath(args.out))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(tmp, "w") as fh:
        for i, name in enumerate(names):
            b = pred.get(i)
            if b is not None:
                fh.write(f"{name}\t{b}\n")
    os.replace(tmp, args.out)


if __name__ == "__main__":
    main()
