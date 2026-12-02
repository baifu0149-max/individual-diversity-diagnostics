"""从逐染色体整数表复算分半相关、深度校正和前20%名单零分布。"""
import argparse
import csv
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
import tempfile
import sys

import numpy as np
import scipy
from scipy.stats import hypergeom

from diagnostics import (OverlapNull, bootstrap_median_splits, correlation, ratio,
                         split_statistics, top)


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(path, rows):
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def checksum(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            result.update(block)
    return result.hexdigest()


def load_samples(sample_path):
    metadata = {}
    for r in read(sample_path):
        sample = r["sample"]
        herd = r.get("herd", r.get("population"))
        if not sample or not herd or sample in metadata:
            raise ValueError("样本名或群体为空，或样本重复")
        depth = float(r["depth"])
        if not np.isfinite(depth) or depth <= 0:
            raise ValueError("深度校正需要每只动物的有效平均测序深度")
        metadata[sample] = herd, depth
    return metadata


def load_counts(count_path, sample_path):
    metadata = load_samples(sample_path)
    records = read(count_path)
    if not records or not metadata:
        raise ValueError("输入表为空")
    chroms = sorted({r["chrom"] for r in records})
    panels = sorted({r["panel"] for r in records})
    ids = sorted(metadata)
    if len(chroms) < 2:
        raise ValueError("分半需要至少两条染色体")
    index = {s: i for i, s in enumerate(ids)}
    ci, pi = {c: i for i, c in enumerate(chroms)}, {p: i for i, p in enumerate(panels)}
    calls = np.zeros((len(panels), len(chroms), len(ids)), dtype="int64")
    het = np.zeros_like(calls)
    seen = set()
    for r in records:
        key = r["panel"], r["chrom"], r["sample"]
        if key in seen or r["sample"] not in index:
            raise ValueError("计数键重复或样本表没有对应个体")
        seen.add(key)
        if r.get("herd") and r["herd"] != metadata[r["sample"]][0]:
            raise ValueError("计数表与样本表中的群体不一致")
        n, h = int(r["called"]), int(r["het"])
        if not 0 <= h <= n:
            raise ValueError("杂合数应处于0和有效分型数之间")
        pos = pi[key[0]], ci[key[1]], index[key[2]]
        calls[pos], het[pos] = n, h
    if len(seen) != len(panels)*len(chroms)*len(ids):
        raise ValueError("计数表需明确列出全部面板×染色体×样本组合，零计数也要有行")
    return metadata, ids, chroms, panels, calls, het


def analyze(count_path, sample_path, output, split_reps=100, seed=2272026, permutations=100000, bootstrap=2000):
    if output.exists():
        raise FileExistsError("输出目录已存在，请使用新目录")
    if split_reps < 1 or permutations < 1 or bootstrap < 0:
        raise ValueError("划分/置换次数应为正数，bootstrap次数应为非负数")
    metadata, ids, chroms, panels, calls, het = load_counts(count_path, sample_path)
    herd = np.array([metadata[s][0] for s in ids])
    depth = np.array([metadata[s][1] for s in ids])
    rng = np.random.default_rng(seed)
    splits = np.zeros((split_reps, len(chroms)), dtype="int8")
    for i in range(split_reps):
        splits[i, rng.permutation(len(chroms))[:len(chroms)//2]] = 1
    null = OverlapNull(permutations=permutations, seed=seed)
    summary, detailed, pairwise, individuals = [], [], [], []
    for group in sorted(set(herd)):
        idx = np.flatnonzero(herd == group)
        values = {}
        for p, name in enumerate(panels):
            c, h, d = calls[p][:, idx], het[p][:, idx], depth[idx]
            scores = ratio(h.sum(0), c.sum(0))
            values[name] = scores
            rows, aggregate, left, right = split_statistics(c, h, d, splits, null)
            intervals = bootstrap_median_splits(left, right, d, bootstrap, seed) if bootstrap else {}
            summary.append(dict(herd=group, panel=name, n=len(idx), **aggregate, **intervals))
            for row in rows:
                detailed.append(dict(herd=group, panel=name, **row))
            for j, i in enumerate(idx):
                individuals.append(dict(herd=group, panel=name, sample=ids[i], depth=depth[i],
                                        het=int(h[:, j].sum()), called=int(c[:, j].sum()), Ho=scores[j]))
        for a, b in combinations(panels, 2):
            pairwise.append(dict(herd=group, left=a, right=b, n=len(idx),
                                 rho_raw=correlation(values[a], values[b]),
                                 rho_depth_adjusted=correlation(values[a], values[b], depth[idx]),
                                 **null.compare(top(values[a]), top(values[b]))))
    distributions = []
    for (n, ka, kb), draws in sorted(null.cache.items()):
        for overlap in range(max(0, ka+kb-n), min(ka, kb)+1):
            distributions.append(dict(n=n, k_left=ka, k_right=kb, overlap=overlap,
                                      probability=float(hypergeom.pmf(overlap, n, ka, kb)), expected=ka*kb/n,
                                      permutation_frequency=float(np.mean(draws == overlap))))
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary)/"results"
        stage.mkdir()
        for name, rows in (("panel_summary", summary), ("split_details", detailed),
                           ("panel_comparisons", pairwise), ("per_animal", individuals),
                           ("overlap_null", distributions)):
            save(stage/(name+".tsv"), rows)
        save(stage/"chromosome_partitions.tsv", [dict(rep=i,
             left=",".join(c for c, v in zip(chroms, row) if v),
             right=",".join(c for c, v in zip(chroms, row) if not v)) for i, row in enumerate(splits)])
        receipt = dict(inputs_sha256={str(p): checksum(p) for p in (count_path, sample_path)}, seed=seed,
                       split_reps=split_reps, permutation_reps=permutations, bootstrap_reps=bootstrap,
                       bootstrap_unit="paired animals within population; conditional on fixed chromosome partitions",
                       depth_adjustment="partial Spearman using ranks of independent sample-average sequencing depth",
                       overlap_null="uniform individual labels conditional on observed list sizes; hypergeometric-equivalent permutation sampling",
                       n_samples=len(ids), n_chromosomes=len(chroms), panels=panels, numpy=np.__version__, scipy=scipy.__version__,
                       python=sys.version, code_sha256={name:checksum(Path(__file__).parent/name) for name in ("analyze_counts.py", "diagnostics.py")})
        (stage/"run.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2), encoding="utf-8")
        stage.rename(output)
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--counts", type=Path, required=True)
    cli.add_argument("--samples", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--splits", type=int, default=100)
    cli.add_argument("--seed", type=int, default=2272026)
    cli.add_argument("--permutations", type=int, default=100000)
    cli.add_argument("--bootstrap", type=int, default=2000)
    args = cli.parse_args()
    analyze(args.counts, args.samples, args.output, args.splits, args.seed, args.permutations, args.bootstrap)
    print(args.output.resolve())
