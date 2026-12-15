#!/usr/bin/env python3
"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Reads a batch file from /input/<id>.in and writes answers to
/output/<id>.out (every file in /input is processed). Falls back to
stdin -> stdout when /input is missing or empty.
Python 3.13, standard library only.

Method: adjacency as int bitmasks; split into connected components;
leaf reduction (a leaf's neighbour belongs to some minimum cover);
bipartite components solved by maximum matching (Koenig's theorem);
remaining components via minimum cover = N - maximum independent set,
computed as a maximum clique on the complement graph with a
Tomita-style branch and bound using a greedy-colouring bound.
"""
import os
import sys

INPUT_DIR = "/input"
OUTPUT_DIR = "/output"


def _components(comp, adj):
    """Yield connected components (as vertex masks) of the induced
    subgraph on comp, ignoring isolated vertices."""
    rest = comp
    while rest:
        lsb = rest & -rest
        if adj[lsb.bit_length() - 1] & comp == 0:
            rest ^= lsb
            continue
        seen = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & comp & ~seen
            seen |= frontier
        yield seen
        rest &= ~seen


def _leaf_reduce(comp, adj):
    """Apply the leaf rule until min degree >= 2 or empty.

    If v is a leaf with neighbour u, some minimum cover contains u:
    take u, delete it, repeat. Returns (taken, remaining_mask).
    Isolated vertices are dropped (never needed)."""
    taken = 0
    while comp:
        progress = False
        m = comp
        while m:
            b = m & -m
            m ^= b
            if not comp & b:
                continue
            nbrs = adj[b.bit_length() - 1] & comp
            if nbrs == 0:
                comp ^= b
                progress = True
            elif nbrs & (nbrs - 1) == 0:
                # Leaf: take its only neighbour.
                comp &= ~nbrs
                taken += 1
                progress = True
                break
        if not progress:
            break
    return taken, comp


def _bipartite_cover(comp, adj):
    """Minimum cover size if the component is bipartite, else None.
    Koenig: equals maximum matching size (Kuhn's algorithm)."""
    color = {}
    left = []
    m = comp
    while m:
        b = m & -m
        m ^= b
        v = b.bit_length() - 1
        if v in color:
            continue
        color[v] = 0
        left.append(v)
        stack = [v]
        while stack:
            u = stack.pop()
            nbrs = adj[u] & comp
            while nbrs:
                nb = nbrs & -nbrs
                nbrs ^= nb
                w = nb.bit_length() - 1
                if w not in color:
                    color[w] = color[u] ^ 1
                    if color[w] == 0:
                        left.append(w)
                    stack.append(w)
                elif color[w] == color[u]:
                    return None
    match_r = {}

    def augment(u, seen):
        nbrs = adj[u] & comp
        while nbrs:
            nb = nbrs & -nbrs
            nbrs ^= nb
            w = nb.bit_length() - 1
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    size = 0
    for u in left:
        if augment(u, set()):
            size += 1
    return size


def _max_clique(cadj, k):
    """Size of a maximum clique in a k-vertex graph given by local
    adjacency masks cadj. Tomita branch and bound, colouring bound.
    Vertices are assumed ordered so low indices have high degree."""
    # Greedy clique for an initial lower bound.
    best = 0
    cand = (1 << k) - 1
    while cand:
        b = cand & -cand
        best += 1
        cand &= cadj[b.bit_length() - 1]

    def color_sort(p):
        """Greedy colouring of candidate mask p; returns parallel lists
        of vertices and colour numbers, colours non-decreasing."""
        verts = []
        cols = []
        colour = 0
        while p:
            colour += 1
            q = p
            while q:
                b = q & -q
                v = b.bit_length() - 1
                verts.append(v)
                cols.append(colour)
                p ^= b
                q &= ~cadj[v]
                q &= ~b
        return verts, cols

    def expand(depth, verts, cols):
        nonlocal best
        for i in range(len(verts) - 1, -1, -1):
            if depth + cols[i] <= best:
                return
            v = verts[i]
            mask = 0
            for u in verts[:i]:
                mask |= 1 << u
            mask &= cadj[v]
            if mask:
                nv, nc = color_sort(mask)
                expand(depth + 1, nv, nc)
            elif depth + 1 > best:
                best = depth + 1

    verts, cols = color_sort((1 << k) - 1)
    if cols and cols[-1] > best:
        expand(0, verts, cols)
    return best


def _component_cover(comp, adj):
    """Minimum vertex cover size of one connected component
    (min degree >= 2, no isolated vertices)."""
    bip = _bipartite_cover(comp, adj)
    if bip is not None:
        return bip
    verts = []
    m = comp
    while m:
        b = m & -m
        m ^= b
        verts.append(b.bit_length() - 1)
    k = len(verts)
    # Order by degree in the original graph ascending (= degree in the
    # complement descending) for a stronger colouring bound.
    verts.sort(key=lambda v: bin(adj[v] & comp).count("1"))
    index = {v: i for i, v in enumerate(verts)}
    full = (1 << k) - 1
    cadj = [0] * k
    for i, v in enumerate(verts):
        nbrs = adj[v] & comp
        mask = 0
        while nbrs:
            b = nbrs & -nbrs
            nbrs ^= b
            mask |= 1 << index[b.bit_length() - 1]
        cadj[i] = full & ~mask & ~(1 << i)
    return k - _max_clique(cadj, k)


def _graph_cover(n, adj):
    total = 0
    stack = [(1 << n) - 1] if n else []
    while stack:
        comp = stack.pop()
        taken, comp = _leaf_reduce(comp, adj)
        total += taken
        if not comp:
            continue
        for sub in _components(comp, adj):
            # Leaf reduction may have created new leaves inside a
            # component only via deletions already handled above;
            # components here have min degree >= 2 unless the split
            # exposed a leaf, so re-check cheaply.
            t2, sub2 = _leaf_reduce(sub, adj)
            total += t2
            if sub2:
                if sub2 == sub:
                    total += _component_cover(sub2, adj)
                else:
                    stack.append(sub2)
    return total


def solve(data):
    """Solve one batch given as bytes; return output as bytes."""
    if not data:
        return b""
    ints = list(map(int, data.split()))
    if not ints:
        return b""
    t = ints[0]
    pos = 1
    answers = []
    for _ in range(t):
        n = ints[pos]
        m = ints[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = ints[pos]
            v = ints[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        answers.append(str(_graph_cover(n, adj)))
    return ("\n".join(answers) + "\n").encode()


def main():
    in_files = []
    if os.path.isdir(INPUT_DIR):
        for name in sorted(os.listdir(INPUT_DIR)):
            path = os.path.join(INPUT_DIR, name)
            if os.path.isfile(path):
                in_files.append(path)
    if not in_files:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    for in_path in in_files:
        with open(in_path, "rb") as fh:
            data = fh.read()
        out = solve(data)
        name = os.path.basename(in_path)
        stem = name.rsplit(".", 1)[0] if "." in name else name
        with open(os.path.join(OUTPUT_DIR, stem + ".out"), "wb") as fh:
            fh.write(out)


if __name__ == "__main__":
    main()
