"""从已掩蔽的逐位点分型矩阵抽取等量随机面板，支持预先固定的分层匹配。"""
import argparse
import csv
import gzip
import json
from pathlib import Path
import tempfile

import numpy as np
from analyze_counts import checksum, load_samples


def count_subset(genotypes, chromosomes, indices):
    names, code = np.unique(chromosomes, return_inverse=True)
    called = np.zeros((len(names), genotypes.shape[1]), dtype="int64")
    het = np.zeros_like(called)
    for start in range(0, len(indices), 4096):
        chosen = indices[start:start+4096]
        block = genotypes[chosen]
        if np.any((block < -1) | (block > 2)):
            raise ValueError("矩阵应以-1表示缺失，0/1/2表示二倍体替代等位剂量")
        for c in np.unique(code[chosen]):
            part = block[code[chosen] == c]
            called[c] += (part >= 0).sum(0)
            het[c] += (part == 1).sum(0)
    return names, called, het


def sample_indices(total, size, rng, pools=None):
    if pools is None:
        return np.sort(rng.choice(total, size, replace=False))
    selected = []
    for pool, count in pools:
        selected.append(rng.choice(pool, int(count), replace=False))
    return np.sort(np.concatenate(selected))


def run(genotype_path, chromosome_path, sample_path, output, size=None, target_path=None,
        strata_path=None, reps=50, seed=20261130):
    if output.exists():
        raise FileExistsError("输出目录已存在，请使用新目录")
    genotype = np.load(genotype_path, mmap_mode="r", allow_pickle=False)
    chromosomes = np.load(chromosome_path, mmap_mode="r", allow_pickle=False)
    samples = load_samples(sample_path)
    if genotype.ndim != 2 or genotype.dtype.kind not in "iu" or chromosomes.shape != (len(genotype),):
        raise ValueError("分型应为整数二维矩阵，每行应有对应染色体")
    if chromosomes.dtype.kind not in "Uiu":
        raise ValueError("染色体标签应为Unicode字符串或整数")
    if genotype.shape[1] != len(samples):
        raise ValueError("样本表的行数/唯一标识应与矩阵列逐一对应")
    target = np.load(target_path, allow_pickle=False) if target_path else None
    if target is not None:
        if target.ndim != 1 or target.dtype.kind not in "iu" or len(np.unique(target)) != len(target) or np.any(target < 0) or np.any(target >= len(genotype)):
            raise ValueError("目标面板应由不重复且有效的零起始位点下标组成")
        if size is not None and size != len(target):
            raise ValueError("指定数量与目标面板大小不同")
        size = len(target)
    if size is None or not 0 < size <= len(genotype) or reps < 1:
        raise ValueError("须给出有效面板大小或目标面板，重复次数应大于0")
    strata = np.load(strata_path, mmap_mode="r", allow_pickle=False) if strata_path else None
    if strata is not None and (target is None or strata.shape != (len(genotype),)):
        raise ValueError("分层匹配需要目标面板及逐位点分层标签")
    pools = None
    if strata is not None:
        if strata.dtype.kind not in "iuUS":
            raise ValueError("分层标签应为完整的整数或字符串")
        labels, counts = np.unique(strata[target], return_counts=True)
        pools = [(np.flatnonzero(strata == label), int(count)) for label, count in zip(labels, counts)]
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary)/"results"
        stage.mkdir()
        draws = np.lib.format.open_memmap(stage/"selected_indices.npy", mode="w+", dtype="int64", shape=(reps, size))
        with gzip.open(stage/"per_chrom_animal.tsv.gz", "wt", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["chrom", "herd", "sample", "panel", "called", "het"])
            for rep in range(reps):
                indices = sample_indices(len(genotype), size, np.random.default_rng([seed, rep]), pools)
                draws[rep] = indices
                chroms, called, het = count_subset(genotype, chromosomes, indices)
                label = ("matched" if strata is not None else "uniform")+f"_{rep:03d}"
                for i, chrom in enumerate(chroms):
                    for j, sample in enumerate(samples):
                        writer.writerow([chrom, samples[sample][0], sample, label, called[i, j], het[i, j]])
        draws.flush()
        del draws
        paths = [genotype_path, chromosome_path, sample_path]+([target_path] if target_path else [])+([strata_path] if strata_path else [])
        report = dict(input_sha256={str(p): checksum(p) for p in paths}, seed=seed, reps=reps, size=size,
                      input_sites=len(genotype), kind="stratum-matched" if strata is not None else "uniform",
                      universe="all rows in the supplied masked genotype matrix, including target rows", numpy=np.__version__,
                      code_sha256=checksum(Path(__file__)))
        (stage/"run.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        stage.rename(output)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--genotypes", type=Path, required=True)
    cli.add_argument("--chromosomes", type=Path, required=True)
    cli.add_argument("--samples", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--size", type=int)
    cli.add_argument("--target-indices", type=Path)
    cli.add_argument("--strata", type=Path)
    cli.add_argument("--reps", type=int, default=50)
    cli.add_argument("--seed", type=int, default=20261130)
    args = cli.parse_args()
    run(args.genotypes, args.chromosomes, args.samples, args.output, args.size, args.target_indices, args.strata, args.reps, args.seed)
    print(args.output.resolve())
