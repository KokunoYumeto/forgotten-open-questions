"""Question 19: a search for closed walks that must go far from home, by hill climbing from random beginnings (needs gcc).
python 19_climb.py 3 20000          20,000 climbs in space, all steps free
python 19_climb.py 3 20000 ends     the same with a prescribed first and last step"""
import sys, os, ctypes, random, subprocess, multiprocessing as mp, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); LIB = os.path.join(tempfile.gettempdir(), 'walk19.dll' if os.name == 'nt' else 'walk19.so')

def job(a):
    seed, D, ends = a; R = random.Random(seed)
    while 1:                                                           # three to eight different steps, each taken up to twenty times
        m = [R.choice([1] * 5 + [2, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20]) for _ in range(R.randint(3, 8))]; N = 1
        if ends: m[0] = m[1] = 1
        for x in m: N *= x + 1
        if 60 <= N <= 20000: break
    L = ctypes.CDLL(LIB, **({'winmode': 0} if os.name == 'nt' else {})); L.climb.restype = ctypes.c_double; u = (ctypes.c_double * (D * len(m)))()
    f = L.climb(D, len(m), (ctypes.c_int * len(m))(*m), u, min(40000, int(3e7 / N)), ctypes.c_ulonglong(seed), ends); return f**.5, m, [round(x, 4) for x in u]

if __name__ == '__main__':
    D, n, ends = int(sys.argv[1]), int(sys.argv[2]), int('ends' in sys.argv)
    subprocess.run(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', LIB, os.path.join(HERE, '19_climb.c'), '-lm'], check=True)
    with mp.Pool(max(1, os.cpu_count() - 4)) as P: top = sorted(P.imap_unordered(job, [(s, D, ends) for s in range(1, n + 1)], chunksize=8), key=lambda r: -r[0])[:5]
    print('dimension', D, '| prescribed ends' if ends else '| all free', '|', n, 'climbs | expected at most %.5f | the five farthest:' % ((D + (6 if ends else 3))**.5 / 2)); [print('  %.5f' % f, m) for f, m, u in top]
    print('  steps of the first:', [top[0][2][i:i + D] for i in range(0, len(top[0][2]), D)])
