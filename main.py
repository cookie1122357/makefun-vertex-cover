import os
BIT = [1 << i for i in range(40)]
def tomita(adj, mask):
    comp = [0] * 40
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        comp[v] = mask & ~adj[v] & ~lsb
    cand = mask
    best = 0
    while cand:
        bv = -1
        bd = -1
        m = cand
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (comp[v] & cand).bit_count()
            if d > bd:
                bd = d
                bv = v
        best += 1
        cand &= comp[bv]
    bit = BIT
    buffers = []
    notcomp = [~c for c in comp]
    def expand(p, depth, comp=comp, notcomp=notcomp, bit=bit, buffers=buffers):
        nonlocal best
        while len(buffers) <= depth:
            buffers.append(([0] * 64, [0] * 64))
        verts, cols = buffers[depth]
        k = 0
        uncolored = p
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts[k] = v
                cols[k] = color
                k += 1
                uncolored ^= lsb
                avail ^= lsb
                avail &= notcomp[v]
        for i in range(k - 1, -1, -1):
            if depth + cols[i] <= best:
                return
            v = verts[i]
            new_p = p & comp[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            p ^= bit[v]
    expand(mask, 0)
    return best
def cover(n, adj, edges):
    bit = BIT
    if n >= 20 and edges is not None:
        deg = [adj[i].bit_count() for i in range(n)]
        avg = sum(deg)
        if min(deg) != max(deg) and 8 * n <= avg <= 16 * n:
            order = sorted(range(n), key=deg.__getitem__)
            pos = [0] * n
            for i, v in enumerate(order):
                pos[v] = i
            new = [0] * n
            for u, v in edges:
                pu = pos[u]; pv = pos[v]
                new[pu] |= bit[pv]; new[pv] |= bit[pu]
            adj = new
    alive=(1<<n)-1
    mis=0
    while alive:
        changed = False
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & alive
            d = nb.bit_count()
            if d == 0:
                mis += 1
                alive ^= lsb
                changed = True
            elif d == 1:
                mis += 1
                alive &= ~(lsb | nb)
                changed = True
                break
            elif d == 2:
                a = (nb & -nb).bit_length() - 1
                b = (nb ^ bit[a]).bit_length() - 1
                if adj[a] >> b & 1:
                    mis += 1
                    alive &= ~(lsb | nb)
                else:
                    alive &= ~(lsb | bit[b])
                    mis += 1
                    adj[a] = (adj[a] | adj[b]) & alive & ~bit[a]
                    mm = adj[a]
                    while mm:
                        e = mm & -mm
                        adj[e.bit_length() - 1] |= bit[a]
                        mm ^= e
                changed = True
                break
        if not changed:
            break
    rest = alive
    while rest:
        lsb = rest & -rest
        comp_mask = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            m = frontier
            while m:
                e = m & -m
                nxt |= adj[e.bit_length() - 1]
                m ^= e
            frontier = nxt & rest & ~comp_mask
            comp_mask |= frontier
        rest &= ~comp_mask
        if comp_mask & (comp_mask - 1) == 0:
            mis += 1
        else:
            mis += tomita(adj, comp_mask)
    return n - mis
def main():
    f = os.listdir('/input')[0]
    a = list(map(int, open('/input/' + f, 'rb').read().split()))
    bit = BIT
    pos = 1
    out = []
    for _ in range(a[0]):
        n = a[pos]
        mm = a[pos + 1]
        pos += 2
        adj = [0] * n
        if 4 * n <= mm <= 8 * n:
            edges = []
            ea = edges.append
            for _ in range(mm):
                u = a[pos]
                v = a[pos + 1]
                pos += 2
                adj[u] |= bit[v]
                adj[v] |= bit[u]
                ea((u, v))
        else:
            edges = None
            for _ in range(mm):
                u = a[pos]
                v = a[pos + 1]
                pos += 2
                adj[u] |= bit[v]
                adj[v] |= bit[u]
        out.append(str(cover(n, adj, edges)))
    open('/output/' + f[:-2] + 'out', 'w').write('\n'.join(out))
main()
# min vertex cover = n - max independent set (kernel reductions + Tomita coloring)
# grind2: degree relabel gated to 4n<=m<=8n, no measured regression
# grind3: per-depth coloring buffers (order preserved), cold practice +5%
