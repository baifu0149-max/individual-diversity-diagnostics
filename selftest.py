"""实跑公开命令入口，并独立核对计数、相关、零分布和分层抽样。"""
import csv
from collections import defaultdict
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.stats import spearmanr

from analyze_counts import load_counts, read
from make_example import make
from random_panels import run

HERE = Path(__file__).resolve().parent


def command(script, *args):
    process = subprocess.run([sys.executable, "-B", str(HERE/script), *map(str, args)],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    if process.returncode:
        raise RuntimeError(process.stdout.decode(errors="replace")+process.stderr.decode(errors="replace"))


def main():
    command("verify_methods.py")
    with tempfile.TemporaryDirectory(prefix="多样性 toolkit ") as temporary:
        base = Path(temporary)
        example = base/"example"
        make(example)
        command("analyze_counts.py", "--counts", example/"counts.tsv", "--samples", example/"samples.tsv",
                "--output", base/"counts_result", "--splits", 12, "--permutations", 10000, "--bootstrap", 25)
        command("scan_vcf.py", "--vcf", example/"cohort.vcf", "--samples", example/"samples.tsv",
                "--contigs", example/"contigs.txt", "--output", base/"scan_result")
        scan = {(r["chrom"], r["sample"]):(int(r["called"]), int(r["het"]))
                for r in read(base/"scan_result/per_chrom_animal.tsv") if r["panel"] == "primary"}
        frozen = {(r["chrom"], r["sample"]):(int(r["called"]), int(r["het"]))
                  for r in read(example/"counts.tsv") if r["panel"] == "primary"}
        assert scan == frozen
        independent = {key:[0, 0] for key in frozen}
        with (example/"cohort.vcf").open(encoding="utf-8") as vcf:
            for line in vcf:
                if line.startswith("#CHROM"):
                    names = line.rstrip().split("\t")[9:]
                if line.startswith("#"):
                    continue
                fields = line.rstrip().split("\t")
                calls = []
                for value in fields[9:]:
                    gt, dp, gq = value.split(":")
                    calls.append(sum(map(int, gt.split("/"))) if int(dp) >= 5 and int(gq) >= 30 else -1)
                if any(sum(g >= 0 for g in calls[start:start+12])*100 < 95*12 for start in (0, 12)):
                    continue
                good = [g for g in calls if g >= 0]
                if sum(good) in (0, 2*len(good)):
                    continue
                for sample, gt in zip(names, calls):
                    independent[fields[0], sample][0] += gt >= 0
                    independent[fields[0], sample][1] += gt == 1
        q30 = {(r["chrom"], r["sample"]):(int(r["called"]), int(r["het"]))
               for r in read(base/"scan_result/per_chrom_animal.tsv") if r["panel"] == "gq30_only"}
        assert q30 == {k:tuple(v) for k, v in independent.items()}
        assert (base/"scan_result/gq_pass_rates.svg").stat().st_size > 1000
        definitions = read(base/"counts_result/chromosome_partitions.tsv")
        first = definitions[0]
        sample_rows = read(example/"samples.tsv")
        ids = sorted(r["sample"] for r in sample_rows if r["herd"] == "demo_A")
        depth = np.array([float(next(r["depth"] for r in sample_rows if r["sample"] == s)) for s in ids])
        halves = []
        for side in ("left", "right"):
            positions = first[side].split(",")
            halves.append(np.array([sum(frozen[c, s][1] for c in positions)/sum(frozen[c, s][0] for c in positions) for s in ids]))
        actual = next(r for r in read(base/"counts_result/split_details.tsv") if r["herd"] == "demo_A" and r["panel"] == "primary" and r["split"] == "0")
        rho = spearmanr(halves[0], halves[1]).statistic
        a, b = (spearmanr(values, depth).statistic for values in halves)
        adjusted = (rho-a*b)/math.sqrt((1-a*a)*(1-b*b))
        assert abs(float(actual["rho_raw"])-rho) < 1e-12
        assert abs(float(actual["rho_depth_adjusted"])-adjusted) < 1e-12
        nulls = defaultdict(list)
        for row in read(base/"counts_result/overlap_null.tsv"):
            nulls[int(row["n"]), int(row["k_left"]), int(row["k_right"])].append(row)
        for (n, left, right), values in nulls.items():
            assert abs(math.fsum(float(r["probability"]) for r in values)-1) < 1e-12
            assert abs(math.fsum(float(r["probability"])*int(r["overlap"]) for r in values)-left*right/n) < 1e-12
        arguments = [example/"genotypes.npy", example/"chromosomes.npy", example/"samples.tsv"]
        run(*arguments, base/"uniform", target_path=example/"target_indices.npy", reps=3)
        run(*arguments, base/"uniform_repeat", target_path=example/"target_indices.npy", reps=3)
        assert np.array_equal(np.load(base/"uniform/selected_indices.npy"), np.load(base/"uniform_repeat/selected_indices.npy"))
        run(*arguments, base/"matched", target_path=example/"target_indices.npy", strata_path=example/"discovery_strata.npy", reps=3)
        labels = np.load(example/"discovery_strata.npy")
        target = np.load(example/"target_indices.npy")
        expected = np.unique(labels[target], return_counts=True)
        genotype = np.load(example/"genotypes.npy")
        chrom = np.load(example/"chromosomes.npy")
        count_rows = read(base/"matched/per_chrom_animal.tsv.gz")
        for i, chosen in enumerate(np.load(base/"matched/selected_indices.npy")):
            assert len(chosen) == len(np.unique(chosen)) == len(target)
            actual = np.unique(labels[chosen], return_counts=True)
            assert all(np.array_equal(a, b) for a, b in zip(actual, expected))
            for c in np.unique(chrom):
                block = genotype[chosen[chrom[chosen] == c]]
                rows = {r["sample"]: r for r in count_rows if r["chrom"] == c and r["panel"] == f"matched_{i:03d}"}
                for j, metadata in enumerate(sample_rows):
                    row = rows[metadata["sample"]]
                    assert int(row["called"]) == np.count_nonzero(block[:, j] >= 0)
                    assert int(row["het"]) == np.count_nonzero(block[:, j] == 1)
        broken = example/"bad_counts.tsv"
        broken.write_text((example/"counts.tsv").read_text(encoding="utf-8")+"chr1\tdemo_A\tdemo_000\tprimary\t1\t2\n", encoding="utf-8")
        try:
            load_counts(broken, example/"samples.tsv")
        except ValueError:
            pass
        else:
            raise AssertionError("损坏/重复计数应被拒绝")
        try:
            run(*arguments, base/"matched", size=1)
        except FileExistsError:
            pass
        else:
            raise AssertionError("已有输出目录应被保护")
    print(json.dumps(dict(passed=True, tests=["independent formulas and exact enumeration", "VCF vs integer matrix counts",
          "GQ-only panel independent parser",
          "CLI depth-adjusted split correlation", "overlap null normalization and expectation", "uniform draw reproducibility",
          "matched draw strata and counts", "bad input and existing output rejected"]), ensure_ascii=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("请使用普通Python模式运行测试")
    main()
