"""生成小型合成输入，演示数据格式。"""
import argparse
import csv
from pathlib import Path

import numpy as np
from random_panels import count_subset


def make(output):
    if output.exists():
        raise FileExistsError("请选择新的示例目录")
    output.mkdir(parents=True)
    rng = np.random.default_rng(20261130)
    n, sites = 24, 600
    ids = [f"demo_{i:03d}" for i in range(n)]
    depths = np.linspace(10, 24, n)
    group = ["demo_A"]*12+["demo_B"]*12
    chromosome = np.repeat(np.array([f"chr{i}" for i in range(1, 7)]), sites//6)
    frequency = rng.uniform(.1, .5, size=(sites, 1))
    dosage = rng.binomial(2, frequency, size=(sites, n)).astype("int8")
    dp = rng.poisson(depths, size=(sites, n))
    quality = np.minimum(99, np.where(dosage == 1, 35, 3*dp))
    mask = (dp >= 5) & (quality >= 20)
    masked = np.where(mask, dosage, -1).astype("int8")
    called = mask.sum(1)
    alternate = np.where(mask, dosage, 0).sum(1)
    eligible = ((mask[:, :12].sum(1)*100 >= 95*12) & (mask[:, 12:].sum(1)*100 >= 95*12)
                & (alternate > 0) & (alternate < 2*called))
    base_genotypes, base_chromosomes = masked[eligible], chromosome[eligible]
    target = np.arange(0, len(base_genotypes), 10)
    strata = (np.repeat(np.arange(6), sites//6)*2+np.arange(sites) % 2)[eligible]
    np.save(output/"genotypes.npy", base_genotypes)
    np.save(output/"chromosomes.npy", base_chromosomes)
    np.save(output/"target_indices.npy", target)
    np.save(output/"discovery_strata.npy", strata)
    with (output/"samples.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "herd", "depth"])
        writer.writerows(zip(ids, group, depths))
    (output/"contigs.txt").write_text("\n".join(dict.fromkeys(chromosome))+"\n", encoding="utf-8")
    with (output/"counts.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["chrom", "herd", "sample", "panel", "called", "het"])
        for panel, chosen in (("primary", np.arange(len(base_genotypes))), ("target", target)):
            chroms, called, het = count_subset(base_genotypes, base_chromosomes, chosen)
            for c, name in enumerate(chroms):
                for i, sample in enumerate(ids):
                    writer.writerow([name, group[i], sample, panel, called[c, i], het[c, i]])
    with (output/"cohort.vcf").open("w", encoding="utf-8") as f:
        f.write("##fileformat=VCFv4.2\n")
        for c in dict.fromkeys(chromosome):
            f.write(f"##contig=<ID={c},length=1000000>\n")
        for key, kind in (("GT", "String"), ("DP", "Integer"), ("GQ", "Integer")):
            f.write(f'##FORMAT=<ID={key},Number=1,Type={kind},Description="Synthetic {key}">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(ids)+"\n")
        for s in range(sites):
            cells = [f"{('0/0','0/1','1/1')[dosage[s, i]]}:{dp[s, i]}:{quality[s, i]}" for i in range(n)]
            f.write(f"{chromosome[s]}\t{(s % 100+1)*100}\t.\tA\tG\t.\tPASS\t.\tGT:DP:GQ\t"+"\t".join(cells)+"\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, required=True)
    make(cli.parse_args().output)
