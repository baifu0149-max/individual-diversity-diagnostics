"""二等位独立读段模型：从深度和GQ到入选概率与入选后的期望杂合超额。"""
import argparse
import csv
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import binom, poisson


def call_probabilities(depth, threshold, epsilon=.005):
    """矩阵[真实GT,已报GT]，包含GQ阈值，通过率可小于1。"""
    k = np.arange(depth+1)[:, None]
    p = np.array([epsilon, .5, 1-epsilon])
    logl = k*np.log(p)+(depth-k)*np.log1p(-p)
    pl = np.rint(-10*(logl-logl.max(1, keepdims=True))/np.log(10))
    call = np.argmin(pl, axis=1)
    gq = np.minimum(99, np.sort(pl, axis=1)[:, 1])
    result = np.zeros((3, 3))
    for true in range(3):
        mass = binom.pmf(np.arange(depth+1), depth, p[true])
        for observed in range(3):
            result[true, observed] = mass[(call == observed) & (gq >= threshold)].sum()
    return result


def sample_call_probabilities(means, allele_frequency, threshold, minimum_depth, epsilon=.005):
    """逐样本Poisson读深，HWE基因型混合；输出[样本,已报GT]。"""
    if np.any(np.asarray(means) <= 0) or not 0 < allele_frequency < 1:
        raise ValueError("平均深度应大于0，等位频率应在0和1之间")
    prior = np.array([(1-allele_frequency)**2, 2*allele_frequency*(1-allele_frequency), allele_frequency**2])
    maximum = int(poisson.ppf(1-1e-12, np.max(means)))
    conditional = np.stack([prior @ call_probabilities(d, threshold, epsilon)
                            for d in range(minimum_depth, maximum+1)])
    masses = poisson.pmf(np.arange(minimum_depth, maximum+1)[None, :], np.asarray(means)[:, None])
    return masses @ conditional


def count_moments(calls):
    """按有效分型数n递推概率和H、ALT、ALT²的一阶非条件矩。"""
    n = len(calls)
    state = np.zeros((4, n+1))
    state[0, 0] = 1
    for i, (a0, a1, a2) in enumerate(calls):
        missing = 1-a0-a1-a2
        if missing < -1e-10:
            raise ValueError("分型概率总和大于1")
        missing = max(0, missing)
        old = state.copy()
        state *= missing
        state[:, 1:] += (a0+a1+a2)*old[:, :-1]
        state[1, 1:] += a1*old[0, :-1]
        state[2, 1:] += (a1+2*a2)*old[0, :-1]
        state[3, 1:] += 2*(a1+2*a2)*old[2, :-1]+(a1+4*a2)*old[0, :-1]
    return state


def mono_gate(calls, genotype, minimum):
    """全为指定纯合型或缺失，同时有效分型数达到场内门槛的概率。"""
    mass = np.zeros(len(calls)+1)
    mass[0] = 1
    for row in calls:
        old = mass.copy()
        mass *= max(0, 1-row.sum())
        mass[1:] += row[genotype]*old[:-1]
    return mass[minimum:].sum()


def predict_site(herd_calls, call_rate, pooled_polymorphic=True):
    """精确积和递推。场内等权位点Ho和无偏He与原论文同定义。"""
    stats, mono = [], []
    for calls in herd_calls:
        minimum = math.ceil(len(calls)*call_rate-1e-12)
        state = count_moments(calls)
        n = np.arange(minimum, len(calls)+1, dtype=float)
        p, h, alt, alt2 = state[:, minimum:]
        stats.append((p.sum(), np.sum(h/n), np.sum((2*n*alt-alt2)/(n*(2*n-1)))))
        mono.append([mono_gate(calls, g, minimum) for g in (0, 2)])
    passing = math.prod(row[0] for row in stats)
    if pooled_polymorphic:
        passing -= sum(math.prod(row[g] for row in mono) for g in range(2))
    passing = max(0, passing)
    results = []
    for i, (prob, ho, he) in enumerate(stats):
        other = math.prod(row[0] for j, row in enumerate(stats) if j != i)
        # 全部为同一纯合型的事件，其Ho及He都为0，分子无需减。
        results.append(dict(Ho_conditional=ho*other/passing if passing > 1e-300 else np.nan,
                            He_conditional=he*other/passing if passing > 1e-300 else np.nan))
    return passing, results


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError("请选择新的模型输出目录")
    args.output.mkdir(parents=True)
    epsilon = .005
    curves = []
    for d, q in product(range(1, 61), (20, 30)):
        matrix = call_probabilities(d, q, epsilon)
        for gt in range(3):
            curves.append(dict(DP=d, minGQ=q, true_gt=gt, p_any_pass=matrix[gt].sum(),
                               p_correct_pass=matrix[gt, gt], p_wrong_pass=matrix[gt].sum()-matrix[gt, gt]))
    write(args.output/"解析通过概率.tsv", curves)
    examples = []
    for depth, q, cr, freq in product((5, 8, 10, 12, 15, 30), (20, 30), (.95, .98), (.02, .2, .5)):
        means = [np.full(n, depth) for n in (114, 184)]
        calls = [sample_call_probabilities(m, freq, q, 5, epsilon) for m in means]
        probability, estimates = predict_site(calls, cr)
        for herd, values in zip(("Shaanxi_size", "Zhejiang_size"), estimates):
            examples.append(dict(mean_depth=depth, minDP=5, minGQ=q, call_rate=cr,
                                 allele_frequency=freq, herd=herd, retention_probability=probability,
                                 predicted_excess_pp=100*(values["Ho_conditional"]-values["He_conditional"]), **values))
    write(args.output/"理想读段模型_位点入选与杂合超额.tsv", examples)
    (args.output/"模型范围.json").write_text(json.dumps(dict(
        error_probability=epsilon, genotype_prior="HWE at specified allele frequency", depth="independent Poisson per sample",
        GQ="rounded normalized binomial PL gap, capped at 99", call_rate="exact finite-cohort probability, within each herd",
        polymorphism="pooled observed polymorphism, excludes all-called-ref and all-called-alt events",
        Ho="expected sitewise heterozygote fraction conditional on passing site gate",
        He="finite-sample corrected 2p(1-p), expected sitewise conditional on gate",
        status="Ideal-model calculation; real GATK data and high-depth truth remain external validation targets"),
        ensure_ascii=False, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
