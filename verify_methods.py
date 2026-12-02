"""独立验证深度残差、名单零分布及位点门槛的矩递推。"""
from itertools import combinations, product
from pathlib import Path
import json
import math

import numpy as np
from scipy.stats import rankdata, spearmanr, hypergeom
from diagnostics import correlation, row_correlations, OverlapNull, top
from retention_model import count_moments, predict_site, call_probabilities


def main():
    rng = np.random.default_rng(731)
    x, y, depth = rng.normal(size=(3, 20))
    ranks = np.column_stack([rankdata(v) for v in (x, y, depth)])
    cov = np.corrcoef(ranks.T)
    partial = (cov[0, 1]-cov[0, 2]*cov[1, 2])/math.sqrt((1-cov[0, 2]**2)*(1-cov[1, 2]**2))
    assert abs(correlation(x, y)-spearmanr(x, y).statistic) < 1e-12
    assert abs(correlation(x, y, depth)-partial) < 1e-12
    xx = np.stack([x, x.round(), np.full(20, 1), x])
    yy = np.stack([y, y.round(), y, y])
    xx[-1, 0] = np.nan
    for adjustment in (None, depth):
        assert np.allclose(row_correlations(xx, yy, adjustment),
                           [correlation(a, b, adjustment) for a, b in zip(xx, yy)], equal_nan=True, atol=1e-12)
    assert abs(correlation(x, y, np.ones(len(x)))-correlation(x, y)) < 1e-12
    assert np.isnan(row_correlations(np.ones((2, 2)), np.zeros((2, 2)))).all()
    assert np.isnan(row_correlations(np.array([[1., 2., 3.]]), np.array([[2., 1., 3.]]), np.ones(3))).all()
    assert top(np.array([])) is None
    # 8个体中固定3个为名单A，穷举所有大小为3的名单B。
    overlaps = [len(set(c)&{0, 1, 2}) for c in combinations(range(8), 3)]
    for k in range(4):
        assert abs(np.mean(np.array(overlaps) == k)-hypergeom.pmf(k, 8, 3, 3)) < 1e-12
    null = OverlapNull(permutations=100000)
    a = np.array([1, 1, 1, 0, 0, 0, 0, 0], dtype=bool)
    b = np.array([0, 1, 1, 1, 0, 0, 0, 0], dtype=bool)
    result = null.compare(a, b)
    assert result["overlap"] == 2 and result["expected"] == 9/8
    assert abs(result["p_permutation_enriched"]-result["p_exact_enriched"]) < .005
    # 两场各2只，每只缺失或3类GT各有预定概率。独立穷举4^4种分型。
    calls = [rng.dirichlet([2, 3, 2, 2], size=2)[:, :3] for _ in range(2)]
    probability, estimates = predict_site(calls, .5)
    total = 0
    weighted = np.zeros((2, 2))
    flat = np.concatenate(calls)
    for states in product((-1, 0, 1, 2), repeat=4):
        ps = [1-row.sum() if state == -1 else row[state] for row, state in zip(flat, states)]
        mass = math.prod(ps)
        groups = [np.array(states[:2]), np.array(states[2:])]
        valid = [g[g >= 0] for g in groups]
        all_valid = np.concatenate(valid)
        if any(len(g) < 1 for g in valid) or not len(all_valid) or np.all(all_valid == 0) or np.all(all_valid == 2):
            continue
        total += mass
        for i, g in enumerate(valid):
            n = len(g)
            alt = g.sum()
            weighted[i] += mass*np.array([np.mean(g == 1), alt*(2*n-alt)/(n*(2*n-1))])
    assert abs(total-probability) < 1e-12
    for i, values in enumerate(estimates):
        assert np.allclose(weighted[i]/total, [values["Ho_conditional"], values["He_conditional"]], atol=1e-12)
    # 极端全同型及完全杂合情形也应准确，保证多态筛选的分母。
    assert predict_site([np.array([[1., 0, 0]]*4)]*2, .95)[0] == 0
    p, e = predict_site([np.array([[0., 1, 0]]*4)]*2, .95)
    assert p == 1 and all(abs(v["Ho_conditional"]-1) < 1e-12 for v in e)
    assert call_probabilities(5, 30)[0, 0] == 0
    assert call_probabilities(11, 30)[0, 0] > .9
    print("通过：Spearman/深度校正的独立公式、名单零分布穷举、有限样本门槛与杂合超额全枚举。")


if __name__ == "__main__":
    main()
