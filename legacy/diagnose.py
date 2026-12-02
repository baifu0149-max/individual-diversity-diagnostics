"""按群复算杂合度排名，并统计精确分型深度下的质量门槛通过率。"""
import argparse
import csv
import gzip
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import re
import sys
import tempfile

import numpy as np

from quickqc import PANELS, SEED, Tallies, digest, rows, write
from diagnostic_plot import draw


GENOTYPES = ("0/0", "0/1", "1/1")
GT_INDEX = {a + sep + b: int(a) + int(b)
            for a in ("0", "1") for b in ("0", "1") for sep in ("/", "|")}


def read_samples(path):
    metadata = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = set(reader.fieldnames or ())
        herd_col = "herd" if "herd" in columns else "population"
        if not {"sample", herd_col, "depth"} <= columns:
            raise ValueError("样本表需有 sample、herd（或 population）、depth 三列")
        for row in reader:
            sample = (row["sample"] or "").strip()
            herd = (row[herd_col] or "").strip()
            value = (row["depth"] or "").strip()
            if not sample or not herd or sample in metadata:
                raise ValueError(f"样本表第 {reader.line_num} 行的标识为空或重复，或群名为空")
            depth = np.nan
            if value.lower() not in ("", ".", "na", "nan"):
                depth = float(value)
                if not math.isfinite(depth) or depth < 0:
                    raise ValueError(f"{sample} 的个体深度无效")
            metadata[sample] = (herd, depth)
    if not metadata:
        raise ValueError("样本表为空")
    return metadata


def scan(vcf, tallies, metadata, q30_tallies=None):
    with vcf.open("rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    chrom_index = {name: i for i, name in enumerate(tallies.chroms)}
    fields_declared = set()
    known_contigs = set()
    groups = None
    valid_counts = defaultdict(lambda: [0, 0, 0])
    audit = Counter()
    with opener(vcf, "rt", encoding="utf-8-sig") as stream:
        for line_no, line in enumerate(stream, 1):
            if line.startswith("##"):
                match = re.match(r"##FORMAT=<ID=([^,>]+)", line)
                if match:
                    fields_declared.add(match[1])
                contig = re.match(r"##contig=<ID=([^,>]+)", line)
                if contig:
                    known_contigs.add(contig[1])
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "#CHROM":
                names = fields[9:]
                if groups is not None or len(names) != len(metadata) or set(names) != set(metadata):
                    raise ValueError("VCF 与样本表的个体标识集合不一致，或表头重复")
                if not {"GT", "DP", "GQ"} <= fields_declared:
                    raise ValueError("VCF 须声明逐基因型 FORMAT/GT、DP、GQ")
                position = {s: i for i, s in enumerate(names)}
                tallies.order = np.array([position[s] for s in tallies.ids])
                groups = [metadata[s][0] for s in names]
                continue
            if groups is None or len(fields) != 9 + len(groups):
                raise ValueError(f"VCF 第 {line_no} 行的表头或列数异常")
            chrom, _, _, ref, alt, _, filt, _, fmt = fields[:9]
            if chrom not in chrom_index:
                continue
            known_contigs.add(chrom)
            audit["records_on_listed_contigs"] += 1
            if ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt or filt not in ("PASS", "."):
                continue
            ci = chrom_index[chrom]
            tallies.examined[ci] += 1
            layout = fmt.split(":")
            if not {"GT", "DP", "GQ"} <= set(layout):
                audit["cells_missing_required_record_format"] += len(groups)
                continue
            gi, di, qi = [layout.index(key) for key in ("GT", "DP", "GQ")]
            main = np.full(len(groups), -1, dtype=np.int8)
            strict = main.copy()
            q30 = main.copy() if q30_tallies is not None else None
            minimum_length = max(gi, di, qi) + 1
            for i, (group, value) in enumerate(zip(groups, fields[9:])):
                cell = value.split(":")
                if len(cell) < minimum_length:
                    audit["cells_missing_subfield"] += 1
                    continue
                gt = GT_INDEX.get(cell[gi])
                if gt is None:
                    audit["cells_missing_or_nondiploid_gt"] += 1
                    continue
                if cell[di] == "." or cell[qi] == ".":
                    audit["cells_missing_dp_or_gq"] += 1
                    continue
                try:
                    dp, gq = int(cell[di]), int(cell[qi])
                except ValueError as error:
                    raise ValueError(f"VCF 第 {line_no} 行有非整数 DP 或 GQ") from error
                if dp < 0 or gq < 0:
                    raise ValueError(f"VCF 第 {line_no} 行有负 DP 或 GQ")
                counts = valid_counts[group, dp, gt]
                counts[0] += 1
                counts[1] += gq >= 20
                counts[2] += gq >= 30
                if dp >= 5 and gq >= 20:
                    main[i] = gt
                    if dp >= 8 and gq >= 30:
                        strict[i] = gt
                if q30 is not None and dp >= 5 and gq >= 30:
                    q30[i] = gt
            tallies.observe_counts(ci, main, strict)
            if q30_tallies is not None:
                q30_tallies.order = tallies.order
                q30_tallies.observe_counts(ci, q30, q30)
    if groups is None:
        raise ValueError("VCF 缺少 #CHROM 行")
    absent = set(tallies.chroms) - known_contigs
    if absent:
        raise ValueError(f"VCF 头和记录中均找不到染色体 {', '.join(sorted(absent))}")
    audit["eligible_biallelic_snvs"] = int(tallies.examined.sum())
    audit["raw_sample_cells"] = audit["eligible_biallelic_snvs"] * len(groups)
    audit["valid_gt_dp_gq_cells"] = sum(x[0] for x in valid_counts.values())
    return valid_counts, audit


def save_qualities(directory, groups, counts):
    depths = sorted({dp for _, dp, _ in counts})
    def measurements():
        for group in groups:
            for dp in depths:
                for gt, label in enumerate(GENOTYPES):
                    n, p20, p30 = counts.get((group, dp, gt), (0, 0, 0))
                    yield group, dp, label, n, p20, p30, p20/n if n else np.nan, p30/n if n else np.nan
    write(directory / "gq_by_dp_gt.tsv",
          ["herd", "DP", "GT", "n_valid", "n_gq20", "n_gq30", "rate_gq20", "rate_gq30"], measurements())


def shortlist(scores, k):
    ordered = sorted(scores, key=scores.get, reverse=True)
    cutoff = scores[ordered[k-1]]
    return sorted(sample for sample in ordered if scores[sample] >= cutoff)


def save_split_lists(directory, t):
    by_chrom = {c: i for i, c in enumerate(t.chroms)}
    columns = ["herd", "panel", "rep", "n_paired", "k", "n_top_left", "n_top_right", "n_shared",
               "left_ids", "right_ids", "jaccard", "status"]
    with (directory / "split_top20.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows(directory / "chromosome_partitions.tsv"):
            left, right = ([by_chrom[c] for c in row[key].split(",")] for key in ("left", "right"))
            left_het, right_het = (t.het[subset].sum(0) for subset in (left, right))
            left_n, right_n = (t.called[subset].sum(0) for subset in (left, right))
            for group, indices in t.ix.items():
                for j, panel in enumerate(PANELS):
                    paired = [i for i in indices if left_n[j, i] and right_n[j, i]]
                    k = (len(paired) + 4) // 5
                    if not k:
                        writer.writerow([group, panel, row["rep"], 0, 0, "NA", "NA", "NA", "[]", "[]", "NA", "无共同可评个体"])
                        continue
                    scores = [{t.ids[i]: Fraction(int(het[j, i]), int(n[j, i])) for i in paired}
                              for het, n in ((left_het, left_n), (right_het, right_n))]
                    a, b = (shortlist(s, k) for s in scores)
                    shared = len(set(a).intersection(b))
                    union = len(a) + len(b) - shared
                    status = "可估" if len(paired) > 1 and all(len(set(s.values())) > 1 for s in scores) else "个体不足或半组无名次差异"
                    writer.writerow([group, panel, row["rep"], len(paired), k, len(a), len(b), shared,
                                     json.dumps(a, ensure_ascii=False), json.dumps(b, ensure_ascii=False), shared / union, status])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True, help="VCF 或 VCF.GZ")
    parser.add_argument("--samples", type=Path, required=True, help="样本、群组、个体深度的制表符表")
    parser.add_argument("--contigs", type=Path, required=True, help="常染色体名，每行一条")
    parser.add_argument("--out", type=Path, required=True, help="新的输出目录")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("输出目录已存在，请指定新目录")
    try:
        chroms = [line.strip() for line in args.contigs.read_text(encoding="utf-8-sig").splitlines()
                  if line.strip() and not line.lstrip().startswith("#")]
        if len(chroms) < 2 or len(set(chroms)) != len(chroms) or any("," in c for c in chroms):
            raise ValueError("分半需要至少两条互异的常染色体，名称中不能有逗号")
        metadata = read_samples(args.samples)
        tallies = Tallies(chroms, metadata)
        counts, audit = scan(args.vcf, tallies, metadata)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
            stage = Path(tmp) / "result"
            stage.mkdir()
            tallies.save(stage)
            save_qualities(stage, tallies.herds, counts)
            save_split_lists(stage, tallies)
            draw(stage)
            sources = [args.vcf, args.samples, args.contigs]
            code = Path(__file__).resolve().parent
            manifest = {
                "inputs_sha256": {str(p.resolve()): digest(p) for p in sources},
                "code_sha256": {name: digest(code / name) for name in ("quickqc.py", "diagnose.py", "diagnostic_plot.py")},
                "python": sys.version.split()[0], "numpy": np.__version__, "seed": SEED, "samples": len(metadata),
                "herds": tallies.herds, "contigs": chroms, "cell_audit": dict(audit),
                "eligible_snvs_per_contig": dict(zip(chroms, tallies.examined.tolist())),
            }
            (stage / "run.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
            if args.out.exists():
                raise FileExistsError(args.out)
            stage.rename(args.out)
    except (OSError, ValueError) as error:
        parser.exit(2, f"诊断未完成。{error}\n")
    print(args.out.resolve())


if __name__ == "__main__":
    main()
