import os

TABLE = bytes.maketrans(b"#.SE", b"\x00\x01\x01\x01")
TA = bytes.maketrans(b"#.SE", b"0111")


def has_monotone(block, cols, rs, cs, re, ce):
    """Return True iff a path of Manhattan length from S to E exists.

    Only moves that reduce the Manhattan distance to E are allowed. Such a
    path, if it exists, is necessarily a shortest path.
    """
    dr = (re > rs) - (re < rs)
    dc = (ce > cs) - (ce < cs)
    lines = block.translate(TA).split(b"\n")
    width = cols
    start_bit = 1 << (cols - 1 - cs)
    target_bit = 1 << (cols - 1 - ce)

    # Row rs: horizontal propagation from S through open cells.
    O = int(lines[rs], 2)
    x = start_bit
    if dc > 0:
        shift = 1
        mask = O
        while shift <= width:
            x |= (x >> shift) & mask
            mask &= mask >> shift
            shift <<= 1
    elif dc < 0:
        shift = 1
        mask = O
        while shift <= width:
            x |= (x << shift) & mask
            mask &= mask << shift
            shift <<= 1
    if rs == re:
        return bool(x & target_bit)

    # Following rows: cells reachable from above, then horizontal closure.
    r = rs + dr
    while True:
        O = int(lines[r], 2)
        x &= O
        if not x:
            return False
        if dc > 0:
            shift = 1
            mask = O
            while shift <= width:
                x |= (x >> shift) & mask
                mask &= mask >> shift
                shift <<= 1
        elif dc < 0:
            shift = 1
            mask = O
            while shift <= width:
                x |= (x << shift) & mask
                mask &= mask << shift
                shift <<= 1
        if r == re:
            return bool(x & target_bit)
        r += dr


def solve_maze(block):
    # Blocks after the first may lack the final LF; normalize so each row is
    # followed by LF (this also makes fixed-stride row math valid).
    if block[-1] != 10:
        block += b"\n"
    cols = block.find(b"\n")
    stride = cols + 2
    rows = len(block) // (cols + 1)

    ps = block.find(b"S")
    pe = block.find(b"E")
    rs, cs = divmod(ps, cols + 1)
    re, ce = divmod(pe, cols + 1)
    manhattan = abs(rs - re) + abs(cs - ce)
    if manhattan == 1:
        return 1
    if b"#" not in block:
        return manhattan

    # Cheap -1 when S or E is completely walled in (grid edge counts as wall).
    step = cols + 1
    ps = rs * step + cs
    pe = re * step + ce
    if ((cs == 0 or block[ps - 1] == 35) and
            (cs == cols - 1 or block[ps + 1] == 35) and
            (rs == 0 or block[ps - step] == 35) and
            (rs == rows - 1 or block[ps + step] == 35)):
        return -1
    if ((ce == 0 or block[pe - 1] == 35) and
            (ce == cols - 1 or block[pe + 1] == 35) and
            (re == 0 or block[pe - step] == 35) and
            (re == rows - 1 or block[pe + step] == 35)):
        return -1

    if has_monotone(block, cols, rs, cs, re, ce):
        return manhattan

    # Padded flat grid: 0 wall, 1 unvisited open, positive = A distance + 2,
    # negative = -(B distance + 2).
    t = block.translate(TABLE)
    body = b"\x00" + t[:-1].replace(b"\n", b"\x00\x00") + b"\x00"
    st = list(b"\x00" * stride + body + b"\x00" * stride)
    start = (rs + 1) * stride + cs + 1
    target = (re + 1) * stride + ce + 1
    st[start] = 2
    st[target] = -2

    fa = [start]
    fb = [target]
    da = 0
    db = 0
    s = stride
    big = 1 << 60

    # Bidirectional BFS, one full level at a time, expanding the smaller
    # frontier. On a collision finish the level and keep the best candidate.
    while fa and fb:
        if len(fa) <= len(fb):
            frontier = fa
            nd = da + 1
            new_val = nd + 2
            side_a = True
        else:
            frontier = fb
            nd = db + 1
            new_val = -(nd + 2)
            side_a = False

        nxt = []
        append = nxt.append
        best = big
        if side_a:
            for cell in frontier:
                nb = cell - 1
                v = st[nb]
                if v == 1:
                    st[nb] = new_val
                    append(nb)
                elif v < 0:
                    cand = nd - v - 2
                    if cand < best:
                        best = cand

                nb = cell + 1
                v = st[nb]
                if v == 1:
                    st[nb] = new_val
                    append(nb)
                elif v < 0:
                    cand = nd - v - 2
                    if cand < best:
                        best = cand

                nb = cell - s
                v = st[nb]
                if v == 1:
                    st[nb] = new_val
                    append(nb)
                elif v < 0:
                    cand = nd - v - 2
                    if cand < best:
                        best = cand

                nb = cell + s
                v = st[nb]
                if v == 1:
                    st[nb] = new_val
                    append(nb)
                elif v < 0:
                    cand = nd - v - 2
                    if cand < best:
                        best = cand
        else:
            for cell in frontier:
                nb = cell - 1
                v = st[nb]
                if v == 1:
                    st[nb] = new_val
                    append(nb)
                elif v > 1:
                    cand = nd + v - 2
                    if cand < best:
                        best = cand

                nb = cell + 1
                v = st[nb]
                if v == 1:
                    st[nb] = new_val
                    append(nb)
                elif v > 1:
                    cand = nd + v - 2
                    if cand < best:
                        best = cand

                nb = cell - s
                v = st[nb]
                if v == 1:
                    st[nb] = new_val
                    append(nb)
                elif v > 1:
                    cand = nd + v - 2
                    if cand < best:
                        best = cand

                nb = cell + s
                v = st[nb]
                if v == 1:
                    st[nb] = new_val
                    append(nb)
                elif v > 1:
                    cand = nd + v - 2
                    if cand < best:
                        best = cand

        if best != big:
            return best
        if side_a:
            fa = nxt
            da = nd
        else:
            fb = nxt
            db = nd
    return -1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    answers = [str(solve_maze(block)) for block in data.split(b"\n\n")]
    with open(os.path.join(out_dir, stem + ".out"), "w", encoding="ascii", newline="\n") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
