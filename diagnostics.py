"""按染色体计数诊断群内杂合度排名，深度为独立的样本平均测序深度。"""
import math
import numpy as np
from scipy.stats import hypergeom, rankdata


def ratio(het, called):
    return np.divide(het, called, out=np.full(np.shape(het), np.nan), where=called > 0)


def correlation(x, y, depth=None):
    """Spearman；给定depth时为对深度秩线性残差的Pearson相关。"""
    x, y = np.asarray(x), np.asarray(y)
    ok = np.isfinite(x) & np.isfinite(y)
    if depth is not None:
        ok &= np.isfinite(depth)
    if ok.sum() < (4 if depth is not None else 3):
        return np.nan
    a, b = rankdata(x[ok]), rankdata(y[ok])
    if depth is not None:
        design = np.column_stack((np.ones(ok.sum()), rankdata(np.asarray(depth)[ok])))
        a -= design @ np.linalg.lstsq(design, a, rcond=None)[0]
        b -= design @ np.linalg.lstsq(design, b, rcond=None)[0]
    a -= a.mean()
    b -= b.mean()
    norm = np.linalg.norm(a) * np.linalg.norm(b)
    return float(a @ b / norm) if norm > 1e-12 else np.nan


def row_correlations(a, b, depth=None):
    """一行一次划分。完整数据批量计算，缺失行调用同口径单行实现。"""
    if a.shape != b.shape or a.ndim != 2:
        raise ValueError("两套分半数据应为相同形状的二维数组")
    if depth is not None and np.shape(depth) != (a.shape[1],):
        raise ValueError("深度应逐个体对应分半数据")
    if a.shape[1] < (4 if depth is not None else 3):
        return np.full(len(a), np.nan)
    complete = np.isfinite(a).all(axis=1) & np.isfinite(b).all(axis=1)
    result = np.full(len(a), np.nan)
    if depth is not None and not np.isfinite(depth).all():
        return np.array([correlation(x, y, depth) for x, y in zip(a, b)])
    if complete.any():
        x, y = rankdata(a[complete], axis=1), rankdata(b[complete], axis=1)
        if depth is not None:
            design = np.column_stack((np.ones(len(depth)), rankdata(depth)))
            inverse = np.linalg.pinv(design)
            x -= (x @ inverse.T) @ design.T
            y -= (y @ inverse.T) @ design.T
        x -= x.mean(axis=1, keepdims=True)
        y -= y.mean(axis=1, keepdims=True)
        numerator = np.sum(x * y, axis=1)
        denominator = np.linalg.norm(x, axis=1) * np.linalg.norm(y, axis=1)
        result[complete] = np.divide(numerator, denominator, out=np.full(len(x), np.nan), where=denominator > 1e-12)
    for i in np.flatnonzero(~complete):
        result[i] = correlation(a[i], b[i], depth)
    return result


def top(values, fraction=.2):
    values = np.asarray(values)
    if not 0 < fraction <= 1:
        raise ValueError("名单比例应大于0且不超过1")
    if not len(values) or not np.isfinite(values).all() or np.ptp(values) == 0:
        return None
    k = math.ceil(len(values) * fraction)
    return values >= np.sort(values)[-k]


class OverlapNull:
    """条件于实际名单大小的均匀标签置换；用其等价超几何分布抽样。"""
    def __init__(self, permutations=100000, seed=20261129):
        self.permutations = permutations
        self.seed = seed
        self.cache = {}

    def compare(self, a, b):
        if a is None or b is None:
            return dict(k_left=None, k_right=None, overlap=None, expected=None,
                        p_exact_enriched=None, p_exact_depleted=None,
                        p_permutation_enriched=None, p_permutation_depleted=None)
        n, left, right = len(a), int(a.sum()), int(b.sum())
        if len(b) != n:
            raise ValueError("名单的个体集合不一致")
        observed = int(np.count_nonzero(a & b))
        key = n, left, right
        if key not in self.cache:
            rng = np.random.default_rng([self.seed, n, left, right])
            self.cache[key] = np.sort(rng.hypergeometric(left, n-left, right, self.permutations))
        draws = self.cache[key]
        return dict(k_left=left, k_right=right, overlap=observed, expected=left*right/n,
                    p_exact_enriched=float(hypergeom.sf(observed-1, n, left, right)),
                    p_exact_depleted=float(hypergeom.cdf(observed, n, left, right)),
                    p_permutation_enriched=(self.permutations-np.searchsorted(draws, observed)+1)/(self.permutations+1),
                    p_permutation_depleted=(np.searchsorted(draws, observed, side="right")+1)/(self.permutations+1))


def split_statistics(called, het, depth, splits, null):
    """染色体×个体整数和同一组分半掩码，返回逐次和汇总。"""
    left = ratio(splits @ het, splits @ called)
    right = ratio((1-splits) @ het, (1-splits) @ called)
    raw = row_correlations(left, right)
    adjusted = row_correlations(left, right, depth)
    rows = []
    for i, (x, y) in enumerate(zip(left, right)):
        rows.append(dict(split=i, n=len(depth), n_complete=int(np.sum(np.isfinite(x) & np.isfinite(y))),
                         rho_raw=raw[i], rho_depth_adjusted=adjusted[i],
                         **null.compare(top(x), top(y))))
    summary = {}
    for name, values in (("rho_raw", raw), ("rho_depth_adjusted", adjusted)):
        good = values[np.isfinite(values)]
        summary[name+"_valid"] = len(good)
        q = np.quantile(good, [.25, .5, .75]) if len(good) else [np.nan]*3
        summary.update({name+"_"+k: float(v) for k, v in zip(("q25", "median", "q75"), q)})
    return rows, summary, left, right


def bootstrap_median_splits(left, right, depth, repetitions=2000, seed=20261129):
    """在羊场内成对重抽动物，条件于既定染色体划分。"""
    rng = np.random.default_rng(seed)
    draws = np.full((repetitions, 2), np.nan)
    for i in range(repetitions):
        idx = rng.integers(len(depth), size=len(depth))
        for j, d in enumerate((None, depth[idx])):
            values = row_correlations(left[:, idx], right[:, idx], d)
            if np.isfinite(values).any():
                draws[i, j] = np.nanmedian(values)
    out = {}
    for j, name in enumerate(("raw", "depth_adjusted")):
        valid = draws[:, j][np.isfinite(draws[:, j])]
        ci = np.quantile(valid, [.025, .975]) if len(valid) else [np.nan]*2
        out.update({name+"_bootstrap_valid": len(valid), name+"_ci_low": float(ci[0]), name+"_ci_high": float(ci[1])})
    return out
