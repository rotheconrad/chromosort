"""Frozen pre-optimization planner from f95d193, for differential tests only."""

from chromosort.fix_contigs import group_support, summarize_group


def legacy_segment_blocks(blocks, args, include_orientation, progress=None):
    nblocks = len(blocks)
    if nblocks == 0:
        return []

    cost_cache = {}

    def interval_cost(start, end):
        key = (start, end)
        if key not in cost_cache:
            cost_cache[key] = group_support(
                blocks[start:end],
                include_orientation,
            )["discordant_bp"]
        return cost_cache[key]

    # Dynamic programming: retaining a discordant block inside a segment costs
    # its identity-weighted aligned bp; adding a breakpoint pays a fixed penalty.
    dp = [(float("inf"), float("inf"), None) for _ in range(nblocks + 1)]
    dp[0] = (0.0, 0, None)

    for end in range(1, nblocks + 1):
        best = dp[end]
        for start in range(0, end):
            previous_cost, previous_breaks, _ = dp[start]
            if previous_cost == float("inf"):
                continue
            breakpoint_cost = args.breakpoint_penalty_bp if start else 0.0
            breakpoint_count = previous_breaks + (1 if start else 0)
            candidate = (
                previous_cost + interval_cost(start, end) + breakpoint_cost,
                breakpoint_count,
                start,
            )
            if (candidate[0], candidate[1]) < (best[0], best[1]):
                best = candidate
        dp[end] = best

    groups = []
    end = nblocks
    while end > 0:
        start = dp[end][2]
        groups.append(summarize_group(blocks[start:end], include_orientation))
        end = start
    groups.reverse()
    return groups
