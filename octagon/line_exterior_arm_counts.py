"""Verify an integral solution of the sector-resolved eight-step path margins."""
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "thin"))
from theta_incidence_stars import reduced
from theta_profiles import LINES


def path_counts():
    counts = Counter()

    def walk(path, copies):
        level, sector = path[-1]
        if len(path) == 9:
            if level == 8:
                counts[path] += copies
            return
        if level == 8:
            neighbors = {(7, i): 1 for i in range(3)}
        elif level == 0:
            neighbors = {(1, i): 1 for i in range(3)}
        else:
            inward = (level - 1, sector if level > 1 else -1)
            outward = (level + 1, sector if level < 7 else -1)
            neighbors = {inward: 1, outward: 4 if level % 2 else 2}
        if len(path) > 1:
            neighbors[path[-2]] -= 1
        for next_step, choices in neighbors.items():
            assert choices >= 0
            if choices:
                walk(path + (next_step,), copies * choices)

    walk(((8, -1),), 1)
    return counts


def arm_paths(point_distances, heights):
    # Label the root's three points by projection of the first end line's points.
    order = point_distances[:, [0, 7, 14]].argmin(axis=0)
    assert len(set(order)) == 3
    points = point_distances[order]
    incidence = np.column_stack((2 * points, 1 + 2 * points[:, LINES].min(axis=2)))
    sectors = incidence.argmin(axis=0)
    for i in range(3):
        p, l = 7*i, 23+3*i
        slots = (21, p, l, p+1, l+1, p+2, l+2, p+3, 22)
        yield tuple((int(heights[j]), -1 if heights[j] == 8 else int(sectors[j]))
                    for j in slots)


def main():
    _, profiles, lines, _, _, _, heights = reduced()
    expected = path_counts()
    data = json.loads(Path(__file__).with_suffix(".json").read_text())
    actual = Counter()
    partners = Counter()
    assert len({i for i, _ in data}) == len(data)
    for i, multiplicity in data:
        assert type(i) is int and 0 <= i < len(lines)
        assert type(multiplicity) is int and multiplicity > 0
        assert list(heights[i, 21:23]) == [8, 8]
        arms = list(arm_paths(profiles[lines[i]], heights[i]))
        full = sum(all(level == 8 for level, _ in arm[::2]) for arm in arms)
        partners[full] += multiplicity
        for arm in arms:
            actual[arm] += multiplicity
    assert actual == expected and len(expected) == 81 and sum(actual.values()) == 4296
    assert sum(partners.values()) == 1432 and partners[3] == 0
    print("verified all 81 integer path counts; partners by complete arms", dict(sorted(partners.items())))


if __name__ == "__main__":
    main()
