"""只读审计VCF中各类已报GT的质量字段，不替换GQ、不重新分型。"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile


def classify_gt(value):
    if value in ("", ".", "./.", ".|."):
        return "missing"
    alleles = re.split(r"[/|]", value)
    if len(alleles) != 2:
        return "other_ploidy"
    if "." in alleles:
        return "partial"
    if any(a not in ("0", "1") for a in alleles):
        return "invalid_biallelic_GT"
    if alleles[0] != alleles[1]:
        return "heterozygous"
    return "reference_homozygous" if alleles[0] == "0" else "alternate_homozygous"


def number(value, integer=False):
    if value in ("", "."):
        return "missing", None
    try:
        result = float(value)
    except ValueError:
        return "invalid", None
    if not math.isfinite(result) or result < 0 or (integer and not result.is_integer()):
        return "invalid", None
    return "available", result


def audit(vcf, output, max_records=0):
    vcf, output = Path(vcf), Path(output)
    if output.exists():
        raise FileExistsError("输出目录已存在，请使用新目录")
    if max_records < 0:
        raise ValueError("max-records须为零或正整数")
    counters = defaultdict(Counter)
    extrema = defaultdict(dict)
    declarations, samples = {}, None
    records, accepted, cells, line_count = 0, 0, 0, 0
    digest = hashlib.sha256()
    truncated = False
    opener = gzip.open if vcf.suffix.lower() == ".gz" else open
    with opener(vcf, "rb") as stream:
        for raw in stream:
            line_count += 1
            digest.update(raw)
            line = raw.decode("utf-8").rstrip("\r\n")
            if line.startswith("##FORMAT=<"):
                matched = re.search(r"(?:<|,)ID=([^,>]+)", line)
                if matched:
                    declarations[matched.group(1)] = line
                continue
            if line.startswith("##") or not line:
                continue
            if line.startswith("#CHROM\t"):
                if samples is not None:
                    raise ValueError("重复VCF列头")
                head = line.split("\t")
                if len(head) < 10 or head[:9] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]:
                    raise ValueError("需要含样本FORMAT的标准VCF列头")
                samples = head[9:]
                if len(samples) != len(set(samples)):
                    raise ValueError("VCF样本名重复")
                continue
            if line.startswith("#"):
                continue
            if samples is None:
                raise ValueError("变异记录出现在#CHROM列头之前")
            fields = line.split("\t")
            if len(fields) != 9 + len(samples):
                raise ValueError(f"第{line_count}行样本字段数与列头不一致")
            records += 1
            if fields[6] in ("PASS", ".") and fields[3] in "ACGT" and len(fields[3]) == 1 and fields[4] in "ACGT" and len(fields[4]) == 1 and fields[3] != fields[4]:
                accepted += 1
                format_names = fields[8].split(":")
                if len(format_names) != len(set(format_names)):
                    raise ValueError(f"第{line_count}行FORMAT键重复")
                for entry in fields[9:]:
                    values = entry.split(":")
                    if len(values) > len(format_names):
                        raise ValueError(f"第{line_count}行样本值多于FORMAT键")
                    row = dict(zip(format_names, values))
                    gt = classify_gt(row.get("GT", "."))
                    stat = counters[gt]
                    stat["cells"] += 1
                    cells += 1
                    numbers = {}
                    for name in ("DP", "GQ", "RGQ"):
                        state, value = number(row.get(name, "."), integer=(name == "DP"))
                        stat[name + "_" + state] += 1
                        numbers[name] = value
                        if value is not None:
                            previous = extrema[gt].get(name)
                            extrema[gt][name] = [value, value] if previous is None else [min(previous[0], value), max(previous[1], value)]
                    if row.get("PL", ".") not in ("", "."):
                        stat["PL_recorded"] += 1
                    if row.get("GP", ".") not in ("", "."):
                        stat["GP_recorded"] += 1
                    for threshold in (20, 30):
                        if numbers["GQ"] is not None and numbers["GQ"] >= threshold:
                            stat[f"GQ_ge{threshold}"] += 1
                    if gt == "reference_homozygous" and numbers["GQ"] is None and numbers["RGQ"] is not None:
                        stat["GQ_unavailable_RGQ_available"] += 1
                        for threshold in (20, 30):
                            if numbers["RGQ"] >= threshold:
                                stat[f"RGQ_only_ge{threshold}"] += 1
            if max_records and records >= max_records:
                truncated = True
                break
    if samples is None:
        raise ValueError("未找到VCF列头")
    columns = ["reported_GT", "cells"] + [f"{name}_{state}" for name in ("DP", "GQ", "RGQ") for state in ("available", "missing", "invalid")]
    columns += ["GQ_ge20", "GQ_ge30", "PL_recorded", "GP_recorded", "GQ_unavailable_RGQ_available", "RGQ_only_ge20", "RGQ_only_ge30", "GQ_min", "GQ_max"]
    data = []
    for gt, counts in sorted(counters.items()):
        result = {name: int(counts[name]) for name in columns if name not in ("reported_GT", "GQ_min", "GQ_max")}
        result["reported_GT"] = gt
        bounds = extrema[gt].get("GQ", ("", ""))
        result["GQ_min"], result["GQ_max"] = bounds
        data.append(result)
    report = dict(status="COMPLETE", samples=len(samples), records_read=records, accepted_biallelic_PASS_SNPs=accepted,
                  genotype_cells=cells, complete_stream=not truncated,
                  uncompressed_vcf_bytes_sha256=digest.hexdigest(),
                  hash_scope="decompressed VCF bytes read, including headers; prefix only when max-records stops the scan",
                  input_path=str(vcf.resolve()), input_file_bytes=vcf.stat().st_size,
                  max_records=max_records, format_declarations=declarations,
                  reference_GQ_unavailable_RGQ_available=counters["reference_homozygous"]["GQ_unavailable_RGQ_available"],
                  interpretation=["计数仅针对已有记录的PASS或缺省过滤、双等位ACGT SNP。",
                                  "GQ为0与GQ缺失分别记录；PL/GP只统计是否记录，不推导或替代GQ。",
                                  "RGQ单列，未自动补入GQ；字段是否可合用须结合软件说明与预先定义。",
                                  "各类已报GT的字段可用率不等于分型准确率，也不能识别未输出位置的真实GT。"],
                  code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        staged = Path(temporary) / "audit"
        staged.mkdir()
        with (staged / "field_availability.tsv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
        (staged / "audit.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        staged.rename(output)
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--vcf", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--max-records", type=int, default=0, help="0为完整流；正数只审计明示数量的前缀")
    args = cli.parse_args()
    report = audit(args.vcf, args.output, args.max_records)
    print(json.dumps({k: report[k] for k in ("status", "records_read", "genotype_cells", "complete_stream", "reference_GQ_unavailable_RGQ_available")}, ensure_ascii=False))
