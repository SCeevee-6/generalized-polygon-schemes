"""Complete a signed middle table by bipartite matchings and check its girth."""

from collections import Counter, defaultdict, deque
from itertools import combinations, permutations
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching


def complete(levels, factor, other_prefix):
    current = levels[-1]
    result = current * factor
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        for label in np.unique(current[:, i]):
            group = np.flatnonzero(current[:, i] == label)
            edges = defaultdict(list)
            for row in group:
                edges[other_prefix[row,j], other_prefix[row,k]].append(row)
            n = len(group)//factor
            for color in range(factor):
                left, right = zip(*edges)
                graph = csr_matrix((np.ones(len(left)), (left, right)), shape=(n,n))
                matching = maximum_bipartite_matching(graph, perm_type='column')
                assert min(matching) >= 0
                for a,b in enumerate(matching):
                    result[edges[a,b].pop(), i] += color
                    if not edges[a,b]:
                        del edges[a,b]
    levels.append(result)


def graph_girth(levels):
    graph = [[]]
    def add(parent):
        vertex = len(graph)
        graph.append([parent])
        graph[parent].append(vertex)
        return vertex
    last = np.array([[add(0)] for _ in range(3)])
    for factor in (4,2,4,2,4,2):
        last = np.array([[add(p) for p in sector for _ in range(factor)] for sector in last])
    for labels in levels[-1]:
        leaf = last[np.arange(3),labels]
        vertex = len(graph)
        graph.append(list(leaf))
        for p in leaf:
            graph[p].append(vertex)
    assert Counter(map(len,graph)) == {3:2925,5:1755}
    best = 16
    for root in range(len(graph)):
        parents = {root:-1}
        depth = {root:0}
        queue = deque([root])
        while queue:
            a = queue.popleft()
            if 2*depth[a] >= best:
                continue
            for b in graph[a]:
                if b not in parents:
                    parents[b] = a
                    depth[b] = depth[a]+1
                    queue.append(b)
                elif parents[a] != b and parents[b] != a:
                    best = min(best,depth[a]+depth[b]+1)
    return best


def impossible_signed_middles(signed):
    """Test every four-row leaf block via paths in the other two sectors."""
    empty = []
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        occupied = set(zip(signed[:, j], signed[:, k]))
        for label in range(64):
            rows = signed[signed[:, i] == label]
            left, right = rows[:,j], rows[:,k]
            forward = []
            for a in range(len(rows)):
                forward.append({b for b in range(a+1,len(rows))
                                if left[a]//16 != left[b]//16
                                and right[a]//16 != right[b]//16
                                and (left[a],right[b]) not in occupied
                                and (left[b],right[a]) not in occupied})
            if not any(forward[a] & forward[b] & forward[c]
                       for a in range(len(rows)) for b in forward[a]
                       for c in forward[a] & forward[b]):
                empty.append((i,label))
    return empty


def main():
    signed = np.loadtxt(Path(__file__).with_name('middle_signed_candidate.csv'), delimiter=',', dtype=int)
    middle = signed//2
    assert len(set(map(tuple,middle))) == 2048
    q = np.zeros((2048,96), dtype=np.int64)
    edges = []
    for i,j in permutations(range(3),2):
        assert len(set(zip(middle[:,i],signed[:,j]))) == 2048
        q[np.arange(2048),32*i+middle[:,i]] = 1-2*(signed[:,i]%2)
    for i,j in combinations(range(3),2):
        pairs = np.argsort(32*middle[:,i]+middle[:,j]).reshape(-1,2)
        a,b = pairs.T
        assert np.array_equal(middle[a][:,[i,j]],middle[b][:,[i,j]])
        assert (middle[a,3-i-j]//8 != middle[b,3-i-j]//8).all()
        edges.extend(pairs)
    a,b = np.array(edges).T
    dual = csr_matrix((np.ones(len(a)),(a,b)),shape=(2048,2048))
    _,labels = connected_components(dual,directed=False)
    counts = Counter(Counter(labels).values())
    assert counts == {8:221,32:7,56:1}
    gram = q.T@q
    identity = np.eye(96,dtype=np.int64)
    assert not ((gram-32*identity)@(gram-64*identity)@(gram-80*identity)).any()
    assert np.trace(gram)==6144 and np.trace(gram@gram)==417792
    empty = impossible_signed_middles(signed)
    assert empty == [(1,24),(1,26),(1,51)]
    print("Signed middle labels admitting no leaf",empty)
    levels = [np.zeros_like(middle),middle//8,middle//4,middle,signed]
    complete(levels,4,levels[2])
    complete(levels,2,levels[1])
    for depth in range(1,7):
        for i,j in permutations(range(3),2):
            assert len(set(zip(levels[depth][:,i],levels[7-depth][:,j]))) == 2048
    print("Component sizes",dict(counts),"and exact Gram spectrum 32^16, 64^48, 80^32")
    print("All complementary sector prefixes pass. First completion has girth",graph_girth(levels))


if __name__ == '__main__':
    main()
