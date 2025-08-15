import sys
import time

def _get_memory_kb():
    try:
        import psutil  
        proc = psutil.Process()
        return int(proc.memory_info().rss // 1024)  # KB
    except Exception:
        try:
            import resource
            kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            if kb > 10**9:  
                kb = int(kb // 1024)
            return int(kb)
        except Exception:
            return 0

DELTA = 30
ALPHA = [
    [0,   110,  48,  94],
    [110,   0, 118,  48],
    [48, 118,   0, 110],
    [94,  48, 110,   0],
]
CHAR2IDX = {'A':0, 'C':1, 'G':2, 'T':3}
IDX2CHAR = ['A','C','G','T']
GAP_CHAR = '_'

def _is_index_line(s: str) -> bool:
    s = s.strip()
    return s.isdigit()

def _is_dna(s: str) -> bool:
    s = s.strip().upper()
    if not s: return False
    for ch in s:
        if ch not in 'ACGT':
            return False
    return True

def parse_generator_input(path: str):
    with open(path, 'r', encoding='utf-8') as f:
        raw = [line.strip() for line in f if line.strip() != '']
    if not raw:
        raise ValueError("Empty input")

    s1 = raw[0].upper()
    if not _is_dna(s1):
        raise ValueError("First line must be base DNA string")

    i = 1
    idx1 = []
    while i < len(raw) and _is_index_line(raw[i]):
        idx1.append(int(raw[i]))
        i += 1
    if i >= len(raw) or not _is_dna(raw[i]):
        raise ValueError("Second base string not found")
    s2 = raw[i].upper()
    i += 1
    idx2 = []
    while i < len(raw):
        if not _is_index_line(raw[i]):
            raise ValueError(f"Unexpected non-index line at position {i+1}: {raw[i]}")
        idx2.append(int(raw[i]))
        i += 1

    return s1, idx1, s2, idx2

def generate_string(base: str, indices: list[int]) -> str:
    s = base
    for k, pos in enumerate(indices):
        if pos < 0 or pos >= len(s):
            pos = max(0, min(pos, len(s)-1))
        s = s[:pos+1] + s + s[pos+1:]
    expected = (1 << len(indices)) * len(base)
    if len(s) != expected:
        pass
    return s

# ------------- Hirschberg core -------------
def last_row_costs(x: list[int], y: list[int]) -> list[int]:
    """Return DP last row costs for aligning x vs y using standard NW recurrence (linear space)."""
    n = len(y)
    prev = [j * DELTA for j in range(n + 1)]
    for xi in x:
        cur0 = prev[0] + DELTA  
        cur = [cur0]  
        alpha_row = ALPHA[xi]
        pj = prev[0]
        left = cur0
        for j in range(1, n + 1):
            diag = pj + alpha_row[y[j-1]]
            up = prev[j] + DELTA
            left = cur[j-1] + DELTA
            best = diag
            if up < best: best = up
            if left < best: best = left
            cur.append(best)
            pj = prev[j]
        prev = cur
    return prev 

def align_small(x: list[int], y: list[int]) -> tuple[str,str]:
    """Standard DP with full table for tiny instances (when either side ≤ 1 or both small).
       Returns aligned strings using GAP_CHAR.
    """
    m, n = len(x), len(y)
    dp = [[0]*(n+1) for _ in range(m+1)]
    for i in range(1, m+1):
        dp[i][0] = i * DELTA
    for j in range(1, n+1):
        dp[0][j] = j * DELTA
    for i in range(1, m+1):
        xi = x[i-1]
        arow = ALPHA[xi]
        di_1 = dp[i-1]
        di = dp[i]
        for j in range(1, n+1):
            mis = di_1[j-1] + arow[y[j-1]]
            up = di_1[j] + DELTA
            left = di[j-1] + DELTA
            best = mis if mis <= up else up
            if left < best: best = left
            di[j] = best
    i, j = m, n
    ax = []
    ay = []
    while i > 0 and j > 0:
        cost = dp[i][j]
        xi = x[i-1]
        arow = ALPHA[xi]
        if cost == dp[i-1][j-1] + arow[y[j-1]]:
            ax.append(IDX2CHAR[xi])
            ay.append(IDX2CHAR[y[j-1]])
            i -= 1; j -= 1
        elif cost == dp[i-1][j] + DELTA:
            ax.append(IDX2CHAR[xi])
            ay.append(GAP_CHAR)
            i -= 1
        else:
            ax.append(GAP_CHAR)
            ay.append(IDX2CHAR[y[j-1]])
            j -= 1
    while i > 0:
        ax.append(IDX2CHAR[x[i-1]]); ay.append(GAP_CHAR); i -= 1
    while j > 0:
        ax.append(GAP_CHAR); ay.append(IDX2CHAR[y[j-1]]); j -= 1
    ax.reverse(); ay.reverse()
    return (''.join(ax), ''.join(ay))

def hirschberg(x: list[int], y: list[int]) -> tuple[str, str]:
    m, n = len(x), len(y)
    if m == 0:
        return (GAP_CHAR * n, ''.join(IDX2CHAR[v] for v in y))
    if n == 0:
        return (''.join(IDX2CHAR[v] for v in x), GAP_CHAR * m)
    if m == 1 or n == 1:
        return align_small(x, y)

    mid = m // 2
    xL = x[:mid]
    xR = x[mid:]
    L = last_row_costs(xL, y)
    R = last_row_costs(xR[::-1], y[::-1])
    best = None
    bestk = 0
    for i in range(0, n + 1):
        s = L[i] + R[n - i]
        if best is None or s < best:
            best = s
            bestk = i

    yL = y[:bestk]
    yR = y[bestk:]

    a1L, a2L = hirschberg(xL, yL)
    a1R, a2R = hirschberg(xR, yR)
    return (a1L + a1R, a2L + a2R)

def alignment_cost(ax: str, ay: str) -> int:
    """Compute cost from two aligned strings."""
    assert len(ax) == len(ay)
    total = 0
    for a, b in zip(ax, ay):
        if a == GAP_CHAR or b == GAP_CHAR:
            total += DELTA
        else:
            total += ALPHA[CHAR2IDX[a]][CHAR2IDX[b]]
    return int(total)

def solve(input_path: str, output_path: str):
    s1, idx1, s2, idx2 = parse_generator_input(input_path)
    X = generate_string(s1, idx1)
    Y = generate_string(s2, idx2)

    x = [CHAR2IDX[ch] for ch in X]
    y = [CHAR2IDX[ch] for ch in Y]

    mem_before = _get_memory_kb()
    t0 = time.perf_counter()
    a1, a2 = hirschberg(x, y)
    t1 = time.perf_counter()
    mem_after = _get_memory_kb()

    cost = alignment_cost(a1, a2)
    time_ms = (t1 - t0) * 1000.0
    mem_kb = float(max(0, mem_after - mem_before))

    with open(output_path, 'w', encoding='utf-8') as out:
        out.write(str(int(cost)).strip() + '\n')
        out.write(a1 + '\n')
        out.write(a2 + '\n')
        out.write(str(time_ms) + '\n')
        out.write(str(mem_kb))

def main():
    if len(sys.argv) != 3:
        sys.exit(1)
    solve(sys.argv[1], sys.argv[2])

if __name__ == '__main__':
    main()
