"""融合/嵌合候选标记（E7）。

只写 `true/false` 与一句可读的 note，不参与裁决，也不删除模型。
上线前需要人工判读；QC 报告只呈现计数与候选明细。
"""
from collections import defaultdict
from .models import blocks_coverage

MIN_SEGMENT_COVERAGE = 0.8


def _length(blocks):
    return sum(end - start + 1 for start, end in blocks)


def _segment_coverage(blocks, segment):
    """重叠长度占片段与候选成员较短者的比例，作为“互覆”口径。"""
    return blocks_coverage(blocks, segment) / max(1, min(_length(blocks), _length(segment)))


def tandem_fusion_note(model, group, threshold=MIN_SEGMENT_COVERAGE):
    """模型 CDS 在某内含子处切成两段后，两段分别被两个不重叠的邻近模型覆盖。

    `group` 是同一 tandem 邻域内的候选模型（同链、CDS 与模型有重叠、长度比已由调用方筛选）。
    """
    blocks = sorted(model.cds)
    if len(blocks) < 2:
        return ""
    members = [member for member in group if member.key != model.key and member.cds]
    if not members:
        return ""
    overlap_with_model = {m.key: blocks_coverage(m.cds, model.cds) for m in members}
    lengths = {m.key: _length(m.cds) for m in members}
    for index in range(1, len(blocks)):
        left, right = blocks[:index], blocks[index:]
        left_cov = {m.key: _segment_coverage(m.cds, left) for m in members}
        right_cov = {m.key: _segment_coverage(m.cds, right) for m in members}
        left_hits = [m for m in members if left_cov[m.key] >= threshold]
        right_hits = [m for m in members if right_cov[m.key] >= threshold]
        for a in left_hits:
            if right_cov[a.key] >= threshold:
                continue
            if overlap_with_model[a.key] > threshold * lengths[a.key]:
                continue
            for b in right_hits:
                if a.key == b.key:
                    continue
                if left_cov[b.key] >= threshold:
                    continue
                if overlap_with_model[b.key] > threshold * lengths[b.key]:
                    continue
                if blocks_coverage(a.cds, b.cds):
                    continue
                intron_start, intron_end = blocks[index - 1][1] + 1, blocks[index][0] - 1
                return f"tandem split {intron_start}-{intron_end}: {a.source_model} | {b.source_model}"
    return ""


def paralog_chimera_note(model, hits, threshold=MIN_SEGMENT_COVERAGE):
    """前半段与 target A、后半段与 target B 各覆盖 ≥80%；或同一 target 两次不连续命中。"""
    blocks = sorted(model.cds)
    if any(blocks_coverage(hit.cds, model.cds) >= threshold * model.cds_len for hit in hits):
        return ""
    block_lengths = [end - start + 1 for start, end in blocks]
    cumulative = [0]
    for length in block_lengths:
        cumulative.append(cumulative[-1] + length)
    total_len = cumulative[-1]
    cached = []
    for hit in hits:
        overlaps = [blocks_coverage(hit.cds, [block]) for block in blocks]
        prefix = [0]
        for value in overlaps:
            prefix.append(prefix[-1] + value)
        cached.append((hit, prefix, _length(hit.cds)))
    for index in range(1, len(blocks)):
        left_len, right_len = cumulative[index], total_len - cumulative[index]
        left_hits, right_hits = [], []
        for hit, prefix, hit_len in cached:
            if prefix[index] / max(1, min(hit_len, left_len)) >= threshold:
                left_hits.append((hit, prefix, hit_len))
            rest = prefix[-1] - prefix[index]
            if rest / max(1, min(hit_len, right_len)) >= threshold:
                right_hits.append((hit, prefix, hit_len))
        for a, a_prefix, a_len in left_hits:
            if (a_prefix[-1] - a_prefix[index]) / max(1, min(a_len, right_len)) >= threshold:
                continue
            for b, b_prefix, b_len in right_hits:
                if a.target == b.target or a.hit_id == b.hit_id:
                    continue
                if b_prefix[index] / max(1, min(b_len, left_len)) >= threshold:
                    continue
                return (f"protein split: {a.target} "
                        f"({a_prefix[index] / max(1, min(a_len, left_len)):.2f}) | "
                        f"{b.target} ({(b_prefix[-1] - b_prefix[index]) / max(1, min(b_len, right_len)):.2f})")
    by_target = defaultdict(list)
    for hit in hits:
        by_target[hit.target].append(hit)
    for target, values in by_target.items():
        for i in range(len(values)):
            for j in range(i + 1, len(values)):
                a, b = values[i], values[j]
                if a.hit_id == b.hit_id or blocks_coverage(a.cds, b.cds):
                    continue
                covered = blocks_coverage(a.cds, model.cds) + blocks_coverage(b.cds, model.cds)
                if covered / max(1, model.cds_len) >= threshold:
                    return f"protein target {target} hits twice (non-overlapping)"
    return ""


BIN_SIZE = 10000


def _model_index(models):
    by_bin = defaultdict(list)
    for model in models:
        if model.cds:
            start, end = model.cds[0][0] // BIN_SIZE, model.cds[-1][1] // BIN_SIZE
            for index in range(start, end + 1):
                by_bin[(model.chrom, index)].append(model)
    return by_bin


def tandem_neighbors(model, by_bin, args):
    bins = range(model.cds[0][0] // BIN_SIZE, model.cds[-1][1] // BIN_SIZE + 1)
    seen = set()
    neighbors = []
    for index in bins:
        for other in by_bin.get((model.chrom, index), ()):
            if other.key in seen or other.key == model.key or other.strand != model.strand:
                continue
            seen.add(other.key)
            if blocks_coverage(other.cds, model.cds) == 0:
                continue
            if blocks_coverage(other.cds, model.cds) > 0.8 * other.cds_len:
                continue
            ratio = max(other.cds_len, model.cds_len) / max(1, min(other.cds_len, model.cds_len))
            if ratio > args.tandem_cds_ratio:
                continue
            neighbors.append(other)
    return neighbors


def annotate_chimera(models, proteins, args):
    """就地设置 model.fusion_candidate / chimera_candidate / chimera_note。"""
    for model in models:
        model.fusion_candidate = False
        model.chimera_candidate = False
        model.chimera_note = ""
    by_bin = _model_index(models)
    for model in models:
        notes = []
        if len(model.cds) >= 2:
            neighbors = tandem_neighbors(model, by_bin, args)
            if neighbors:
                note = tandem_fusion_note(model, neighbors)
                if note:
                    model.fusion_candidate = True
                    notes.append(note)
        if proteins is not None and model.cds:
            hits = proteins.overlapping_hits(model, args.min_protein_identity)
            if hits:
                note = paralog_chimera_note(model, hits)
                if note:
                    model.chimera_candidate = True
                    notes.append(note)
        if notes:
            model.chimera_note = "; ".join(notes)
