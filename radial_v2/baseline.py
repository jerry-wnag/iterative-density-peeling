"""径向密度分层与双端同步剥离。复用已经验证的五层实验路径。

命令行示例
    python radial_layers.py example/sample68.csv --out out --arcs
    python radial_layers.py points.csv --origin 0 0 --out out
Python 接口
    result = fit_polar(turn, radius)        # 正右方为零，顺时针一整圈为 1
    result = fit_xy(points, origin=(0, 0))  # 标准笛卡尔坐标，纵轴朝上
    labels = result.labels
预测只接收坐标，不使用真值或历史预测。内部行号从 0 开始。
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist


# 复现原实验的固定设置。距离单位与输入坐标相同。
SCALES = (32, 64, 128, 256)
SWEEPS = 16
EPS = 0.05
LINK = 0.125
IQR_FACTOR = 1.5


@dataclass
class Result:
    turn: np.ndarray
    radius: np.ndarray
    xy: np.ndarray
    first: np.ndarray       # -1 下沿，+1 上沿，0 暂留。每列一个起点。
    remaining: np.ndarray   # 首轮结束后剩余点在原数组中的行号
    second: np.ndarray      # 每行只对应 remaining 的一个点
    layers: np.ndarray      # 双端剥离得到的层号
    candidates: np.ndarray  # 每点 5 个布尔值，表示所属候选簇集合
    counts: np.ndarray      # 各尺度下与本点重叠的异色点数
    nearest: np.ndarray     # 争议点所用的无争议点行号，其他点为 -1
    mapped: np.ndarray      # 原图就近分配结果
    component: np.ndarray   # 校准前的同色小团编号
    fragments: list
    thresholds: dict
    labels: np.ndarray      # 校准后的最终簇号


def coordinates(t, r):
    angle = 2 * np.pi * t
    return np.column_stack((r * np.cos(angle), -r * np.sin(angle)))


def sectors(t, n, offset):
    """原角 offset=0，叠角 offset=0.5。扇区左闭右开，末端回绕。"""
    return np.floor(n * t - offset).astype(int) % n


def extremes(t, r, n, side):
    """旋转只改变弧长坐标，不改变半径，直接从轨迹的半径求极值。"""
    signed = side * r
    take = np.zeros(len(r), dtype=bool)
    for offset in (0, 0.5):
        k = sectors(t, n, offset)
        highest = np.full(n, -np.inf)
        np.maximum.at(highest, k, signed)
        take |= signed == highest[k]
    return take


def edge_distance(t, xy, active):
    """按方位排序的同一侧轮廓。计算到所有闭合线段的最短距离。"""
    idx = np.flatnonzero(active)
    if not idx.size:
        return np.full(len(t), np.inf)
    a = xy[idx[np.argsort(t[idx])]]
    v = np.roll(a, -1, axis=0) - a
    w = xy[:, None, :] - a
    # 1e-30 是沿用的零长度线段分母保护。
    u = np.clip((w * v).sum(axis=-1) / np.maximum((v * v).sum(axis=-1), 1e-30), 0, 1)
    return np.linalg.norm(w - u[:, :, None] * v, axis=-1).min(axis=1)


def boundary(t, r, xy, side):
    """单侧由粗到细。一次只接纳贴近上一级轮廓的细角极值。"""
    active = extremes(t, r, SCALES[0], side)
    for n in SCALES[1:]:
        d = edge_distance(t, xy, active)
        active |= extremes(t, r, n, side) & (d <= 2 * EPS)
    d = edge_distance(t, xy, active)
    return active | (d <= 2 * EPS), d


def min_to(D, rows, cols):
    """D 的对角线为正无穷，因而自动排除本点。"""
    if len(cols) == 0:
        return np.full(len(rows), np.inf)
    return D[np.ix_(rows, cols)].min(axis=1)


def propagate(z, D):
    """每步先算两侧距离，再同步写入。只更新还未取得临时归属的点。"""
    while True:
        ids = np.flatnonzero(z == 0)
        dl = min_to(D, ids, np.flatnonzero(z == -1))
        dh = min_to(D, ids, np.flatnonzero(z == 1))
        take = np.minimum(dl, dh) <= LINK
        if not np.any(take):
            break
        z[ids[take]] = np.where(dl[take] < dh[take], -1, 1)


def recover(t, r, xy, z, D):
    """两端共用一份余点。只向下一层试探一次，所有提议算完再回收。"""
    ids = np.flatnonzero(z == 0)
    if not ids.size:
        return
    proposals = []
    for side in (-1, 1):
        selected, _ = boundary(t[ids], r[ids], xy[ids], side)
        cand = ids[selected]
        here = min_to(D, cand, np.flatnonzero(z == side))
        there = min_to(D, cand, cand)
        good = here < there
        proposals.extend(zip(here[good], cand[good], [side] * int(good.sum())))
    # 复现旧实现的 (距离, 行号, 方向) 排序和首次写入。
    for _, i, side in sorted(proposals):
        if z[i] == 0:
            z[i] = side


def one_offset(t, r):
    """一个切分起点的一轮双端判定。这里不会永久删除任何点。"""
    xy = coordinates(t, r)
    D = cdist(xy, xy)
    np.fill_diagonal(D, np.inf)
    low, dl = boundary(t, r, xy, -1)
    high, dh = boundary(t, r, xy, 1)
    z = np.zeros(len(t), dtype=np.int8)
    z[low & (~high | (dl < dh))] = -1
    z[high & (~low | (dh < dl))] = 1
    propagate(z, D)
    recover(t, r, xy, z, D)
    return z


def phase_votes(t, r):
    """16 个切分起点均独立使用整轮输入。"""
    return np.column_stack([
        one_offset((t + j / (2 * SCALES[0] * SWEEPS)) % 1, r)
        for j in range(SWEEPS)
    ])


def peel_pairs(t, r):
    """既有五层规则，第一轮两端各须全票，第二轮各须过半。"""
    z = np.full(len(t), 3, dtype=int)
    first = phase_votes(t, r)
    z[np.all(first == -1, axis=1)] = 1
    z[np.all(first == 1, axis=1)] = 5
    remaining = np.flatnonzero(z == 3)
    second = phase_votes(t[remaining], r[remaining])
    z[remaining[np.sum(second == -1, axis=1) > SWEEPS / 2]] = 2
    z[remaining[np.sum(second == 1, axis=1) > SWEEPS / 2]] = 4
    return z, first, remaining, second


def map_back(t, r, xy, p):
    """同扇区内半径带相交，等价于将它们扫回原角后有重叠。"""
    delta = np.abs(r[:, None] - r[None, :])
    # 与原 overlap.py 一致的浮点容差，不改变物理带宽。
    different_touching = (p[:, None] != p[None, :]) & (delta <= 2 * EPS + 1e-12)
    candidates = np.zeros((len(t), 5), dtype=bool)
    candidates[np.arange(len(t)), p - 1] = True
    counts = []
    for n in SCALES[1:]:
        for shift in (0, 0.5):
            k = sectors(t, n, shift)
            overlap = different_touching & (k[:, None] == k[None, :])
            counts.append(overlap.sum(axis=1))
            for c in range(1, 6):
                candidates[:, c - 1] |= overlap[:, p == c].any(axis=1)
    disputed = candidates.sum(axis=1) > 1
    ids = np.flatnonzero(disputed)
    nearest = np.full(len(t), -1, dtype=int)
    z = p.copy()
    if ids.size:
        # 所有争议点一起排除，防止自行投票和连锁改判。
        anchors = np.flatnonzero(~disputed)
        if not anchors.size:
            raise ValueError("没有无争议点，既有就近规则无法判定。")
        d = np.linalg.norm(xy[ids, None, :] - xy[None, anchors, :], axis=2)
        d[~candidates[ids][:, p[anchors] - 1]] = np.inf
        if not np.all(np.isfinite(d.min(axis=1))):
            raise ValueError("争议点的候选簇内缺少无争议点，既有规则没有回退判据。")
        nearest[ids] = anchors[d.argmin(axis=1)]
        z[ids] = p[nearest[ids]]
    return z, candidates, np.column_stack(counts), nearest


def calibrate(xy, p):
    """最后一次同色小团就近校准。距离按团外最近点对计算。"""
    D = cdist(xy, xy)
    np.fill_diagonal(D, np.inf)
    n, group = connected_components((p[:, None] == p[None, :]) & (D <= LINK),
                                    directed=False)
    pieces = [np.flatnonzero(group == i) for i in range(n)]
    src = np.array([p[m[0]] for m in pieces])
    dist = np.array([D[m].min(axis=0) for m in pieces])
    dist[np.arange(n)[:, None] == group[None, :]] = np.inf
    same = np.where(src[:, None] == p[None, :], dist, np.inf)
    other = np.where(src[:, None] != p[None, :], dist, np.inf)
    a, b = same.min(axis=1), other.min(axis=1)
    j = other.argmin(axis=1)
    dest = p[j]
    stats = {}
    for c in np.unique(src):
        values = a[src == c]
        # 只有一个同色团时没有团间分布。与旧代码对 inf 算分位数
        # 所得到的 NaN 比较结果一致，不用其他簇的阈值代替。
        if values.size == 1:
            q1 = q3 = np.nan
        else:
            q1, q3 = np.percentile(values, [25, 75])
        stats[c] = (q1, q3, q3 + IQR_FACTOR * (q3 - q1))
    far = np.array([stats[c][2] for c in src])
    close = np.array([stats[c][1] for c in dest])
    proposed = (a > far) & (b <= close) & (b < a)
    accepted = proposed & ~proposed[group[j]]
    result = np.where(accepted, dest, src)[group]
    info = [(i, len(m), src[i], a[i], dest[i], b[i], int(j[i]) if np.isfinite(b[i]) else -1,
             far[i], close[i], int(proposed[i]), int(accepted[i])) for i, m in enumerate(pieces)]
    return result, group, info, stats


def fit_polar(turn, radius):
    t = np.asarray(turn, dtype=float)
    r = np.asarray(radius, dtype=float)
    if t.ndim != 1 or r.shape != t.shape or not t.size:
        raise ValueError("角度和半径须为等长、非空的一维数组。")
    if not np.isfinite(t).all() or not np.isfinite(r).all() or np.any(r < 0):
        raise ValueError("坐标须为有限数，半径不得为负。")
    t = t % 1
    xy = coordinates(t, r)
    p, first, remaining, second = peel_pairs(t, r)
    mapped, candidates, counts, nearest = map_back(t, r, xy, p)
    final, component, groups, stats = calibrate(xy, mapped)
    return Result(t, r, xy, first, remaining, second, p, candidates, counts,
                  nearest, mapped, component, groups, stats, final)


def fit_xy(points, origin):
    """指定共同原点，没有自动选中心或改变尺度的步骤。"""
    x = np.asarray(points, dtype=float)
    o = np.asarray(origin, dtype=float)
    if x.ndim != 2 or x.shape[1] != 2 or o.shape != (2,):
        raise ValueError("points 为 N×2，origin 为长度 2 的坐标。")
    dx, dy = (x - o).T
    return fit_polar((-np.arctan2(dy, dx) / (2 * np.pi)) % 1, np.hypot(dx, dy))


def save_table(path, header, rows):
    with Path(path).open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.writer(f)
        w.writerow(header.split(','))
        w.writerows(rows)


def arc_rows(ids, q):
    """导出精确几何参数。回绕扇区的 end_turn 可大于 1。"""
    for n in SCALES:
        for offset in (0, 0.5):
            k = sectors(q.turn, n, offset)
            for i, key in enumerate(ids):
                start = (k[i] + offset) / n
                r = q.radius[i]
                yield (key, n, k[i] + 1 + offset, start, start + 1 / n, r,
                       max(0., r - EPS), r + EPS, 2 * np.pi * r, q.layers[i])


def export(out, ids, q, arcs=False):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    save_table(out / 'labels.csv', 'id,turn,r,x_rel,y_rel,layer,disputed,mapped,fragment,cluster',
               ((key, q.turn[i], q.radius[i], *q.xy[i], q.layers[i], int(q.nearest[i] >= 0),
                 q.mapped[i], q.component[i], q.labels[i]) for i, key in enumerate(ids)))
    names = ','.join(f'phase_{j:02}' for j in range(SWEEPS))
    def vote_rows():
        for k, rows, votes in ((1, range(len(ids)), q.first), (2, q.remaining, q.second)):
            for i, v in zip(rows, votes):
                yield (k, ids[i], int((v == -1).sum()), int((v == 1).sum()),
                       int((v == 0).sum()), *v)
    save_table(out / 'votes.csv', 'round,id,inner,outer,held,' + names, vote_rows())
    def conflict_rows():
        for i in np.flatnonzero(q.nearest >= 0):
            j = q.nearest[i]
            options = '|'.join(map(str, np.flatnonzero(q.candidates[i]) + 1))
            yield (ids[i], q.layers[i], *q.counts[i], options, ids[j],
                   np.linalg.norm(q.xy[i] - q.xy[j]), q.mapped[i])
    save_table(out / 'disputes.csv',
               'id,before,orig64,shift64,orig128,shift128,orig256,shift256,options,nearest_id,distance,after',
               conflict_rows())
    save_table(out / 'fragments.csv',
               'fragment,count,source,a,target,b,nearest_other_id,far_cut,near_cut,proposed,accepted',
               ((*row[:6], ids[row[6]] if row[6] >= 0 else '', *row[7:]) for row in q.fragments))
    save_table(out / 'quartiles.csv', 'cluster,Q1,Q3,far_cut',
               ((k, *v) for k, v in q.thresholds.items()))
    if arcs:
        save_table(out / 'arcs.csv',
                   'id,n,column,start_turn,end_turn,r,radial_low,radial_high,circumference,layer',
                   arc_rows(ids, q))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input', type=Path, help='CSV，字段为 id,turn,r 或 id,x,y')
    parser.add_argument('--out', type=Path, default=Path('out'), help='输出目录')
    parser.add_argument('--origin', type=float, nargs=2, metavar=('X0','Y0'),
                        help='笛卡尔坐标输入时指定共同原点')
    parser.add_argument('--arcs', action='store_true', help='同时导出各扇区圆弧及展开长度')
    args = parser.parse_args()
    with args.input.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        fields = set(reader.fieldnames or ())
        rows = list(reader)
    if not rows:
        parser.error('CSV 无数据行。')
    ids = [row.get('id', str(i)) for i, row in enumerate(rows)]
    if len(set(ids)) != len(ids) or '' in ids:
        parser.error('输入 id 须唯一且非空，也可省略 id 列。')
    if args.origin is not None and {'x','y'} <= fields:
        q = fit_xy([[float(row['x']),float(row['y'])] for row in rows], args.origin)
    elif args.origin is None and {'turn','r'} <= fields:
        q = fit_polar([float(row['turn']) for row in rows], [float(row['r']) for row in rows])
    else:
        parser.error('请提供 turn,r，或提供 x,y 并用 --origin X0 Y0 指定原点。')
    export(args.out, ids, q, args.arcs)
    print(f'点数 {len(ids)}，争议 {sum(q.nearest >= 0)}，就近换簇 {sum(q.layers != q.mapped)}，'
          f'小团校准改动 {sum(q.mapped != q.labels)}')
    print('最终各簇点数', np.bincount(q.labels, minlength=6)[1:].tolist())


if __name__ == '__main__':
    main()
