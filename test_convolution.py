"""Compare the compiled kernel with unbounded Python sums, then test failures."""
import random
import sys
from pathlib import Path
import numpy as np
from qaoa_conv import kernel

def check(directory):
    if not __debug__:
        raise SystemExit("Run without -O.")
    assert directory == "tree"
    add = kernel(Path(__file__).resolve().parent / directory)
    rnd = random.Random(773)
    def unpack(out):
        return [int.from_bytes(b.tobytes(), "little", signed=True) for b in out]
    x = np.array([[3, 1<<62], [-3, -(1<<62)], [0, -17]], dtype=np.int64)
    y = np.array([[-2, 1<<45], [2, 1<<45], [0, 41]], dtype=np.int64)
    # Deliberately begin one 64-bit word after the base of the allocation.
    storage = np.zeros(24, dtype=np.uint64)
    storage[0] = storage[-1] = 73
    out = storage[1:-1].reshape(11, 2)
    ref = [0]*len(out)
    for t in range(24):
        if t:
            x = np.array([(rnd.randrange(-3, 4), rnd.randrange(-2**48, 2**48))
                          for _ in range(11)], dtype=np.int64)
            y = np.array([(rnd.randrange(-2, 3), rnd.randrange(-2**41, 2**41))
                          for _ in range(13)], dtype=np.int64)
        for i, a in x.tolist():
            for j, b in y.tolist():
                ref[5+i+j] += a*b
        add(x, y, out, 5)
        assert unpack(out) == ref and storage[0] == storage[-1] == 73
    def reject(exc, u, w, b=out, k=5):
        before = b.tobytes()
        try:
            add(u, w, b, k)
        except exc:
            assert before == b.tobytes()
            return
        raise AssertionError("malformed input accepted")
    u = np.array([[0, 1]], dtype=np.int64)
    for offset in (-6, 6, -2**63, 2**63-1):
        bad = np.array([[0, 1], [offset, 1], [0, -3]], dtype=np.int64)
        reject(IndexError, u, bad)
        reject(IndexError, bad, u)
    reject(IndexError, np.array([[3, 1]], np.int64), np.array([[3, 1]], np.int64))
    reject(ValueError, x[::2], u)
    reject(ValueError, x[:, :1].copy(), u)
    reject(ValueError, x.astype(np.uint64), u)
    reject(ValueError, x, u, k=-1)
    reject(ValueError, x, u, k=len(out))
    reject(ValueError, out.view(np.int64), u)
    out.flags.writeable = False
    reject(ValueError, u, u)
    for sign in (-1, 1):
        edge = (1<<127)-1 if sign == 1 else -(1<<127)
        last = np.frombuffer(edge.to_bytes(16, "little", signed=True), np.uint64).copy().reshape(1,2)
        reject(OverflowError, u, np.array([[0, sign]], np.int64), last, 0)
    print("PASS", directory, "convolution: 24 signed sums and 18 rejection cases")

if __name__ == "__main__":
    check(sys.argv[1])
