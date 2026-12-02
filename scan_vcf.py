"""沿用已验收的VCF统计器，输出逐染色体计数及已报GT的GQ通过曲线。"""
import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/"legacy"))
from diagnose import read_samples, scan, save_qualities
from quickqc import Tallies, digest, rows


def run(vcf, samples, contigs, output):
    if output.exists():
        raise FileExistsError("输出目录已存在，请使用新目录")
    chroms = [s.strip() for s in contigs.read_text(encoding="utf-8-sig").splitlines() if s.strip()]
    if len(chroms) < 2 or len(set(chroms)) != len(chroms):
        raise ValueError("染色体表应至少有两条互不重复的染色体")
    metadata = read_samples(samples)
    tallies = Tallies(chroms, metadata)
    q30_tallies = Tallies(chroms, metadata)
    counts, audit = scan(vcf, tallies, metadata, q30_tallies)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary)/"results"
        stage.mkdir()
        historical = stage/"historical"
        historical.mkdir()
        tallies.save(historical)
        with (stage/"per_chrom_animal.tsv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["chrom", "herd", "sample", "panel", "called", "het"])
            for row in rows(historical/"per_chrom_animal.tsv"):
                writer.writerow([row[k] for k in ("chrom", "herd", "sample", "panel", "called", "het")])
            for c, chrom in enumerate(chroms):
                for i, sample in enumerate(tallies.ids):
                    writer.writerow([chrom, metadata[sample][0], sample, "gq30_only",
                                     q30_tallies.called[c, 0, i], q30_tallies.het[c, 0, i]])
        save_qualities(stage, tallies.herds, counts)
        data = list(rows(stage/"gq_by_dp_gt.tsv"))
        fig, axes = plt.subplots(1, len(tallies.herds), figsize=(5*len(tallies.herds), 4), squeeze=False, layout="constrained")
        for ax, group in zip(axes.flat, tallies.herds):
            for gt, color in zip(("0/0", "0/1", "1/1"), ("#2166AC", "#B2182B", "#1B7837")):
                values = [r for r in data if r["herd"] == group and int(r["DP"]) <= 60 and int(r["n_valid"]) > 0 and r["GT"] == gt]
                for quality, style in ((20, "--"), (30, "-")):
                    ax.plot([int(r["DP"]) for r in values], [float(r[f"rate_gq{quality}"]) for r in values],
                            style, color=color, label=f"{gt}, GQ >= {quality}")
            ax.set(xlabel="Observed DP", ylabel="Fraction passing GQ", title=group, ylim=(-.03, 1.03))
            ax.legend(fontsize=7)
        fig.savefig(stage/"gq_pass_rates.svg")
        plt.close(fig)
        report = dict(inputs_sha256={str(p): digest(p) for p in (vcf, samples, contigs)}, cell_audit=dict(audit),
                      quality_conditioning="Called diploid GT and available integer DP/GQ; caller accuracy not inferred from these fractions",
                      curve_display="DP<=60; full table retains all observed DP", numpy=np.__version__,
                      gq30_only="DP>=5, GQ>=30, each population CR>=95%, pooled polymorphism re-evaluated",
                      code_sha256={name:digest(HERE/"legacy"/name) for name in ("diagnose.py", "quickqc.py", "diagnostic_plot.py")})
        (stage/"scan.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        stage.rename(output)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--vcf", type=Path, required=True)
    cli.add_argument("--samples", type=Path, required=True)
    cli.add_argument("--contigs", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    run(args.vcf, args.samples, args.contigs, args.output)
    print(args.output.resolve())
