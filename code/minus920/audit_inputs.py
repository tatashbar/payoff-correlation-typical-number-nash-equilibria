"""Audit the printed interval endpoints and mixed coefficient from local inputs."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import re

if not __debug__:
    raise RuntimeError("Enable Python assertion checks")

source = Path(__file__).resolve().parents[2]/"results"
digests = {
    "obstruction": "1404f1c797f542996bc18f37b0de3fe3015b319bfb88e1830252bb000cb12ea4",
    "local_check": "0aebe8a17fed570bd33842aeb1535a1ddad40b8fed2fe27d33d48534795f46f9",
    "dual_intervals": "7af16d6c7a7ccaa3a83ed530bccebb0a6b25de0c73118bcb3632b6918786d081",
}
logs = {}
for key, digest in digests.items():
    p = source / ("dual" if key == "dual_intervals" else "") / (key+".txt")
    data = p.read_bytes()
    assert sha256(data).hexdigest() == digest
    logs[key] = data.decode("ascii")


def endpoints(key, label):
    expr = r"^" + re.escape(label) + r" \[([^,]+), ([^\]]+)\]"
    a, b = map(F, re.search(expr, logs[key], re.M).groups())
    # Both programs use %.17g on binary64 endpoints.  At magnitudes
    # between 0.1 and 2, this pad exceeds a full last decimal place.
    pad = F(1, 10**15)
    assert F("0.1") < a < b < 2
    return a - pad, b + pad


low, high = endpoints("local_check", "RS functional")
assert F(".27724911574") < low < high < F(".27724911592")
lines = logs["dual_intervals"].splitlines()
assert lines[0] == "anchor -9 20"
boxes = []
for line in lines[1:7]:
    tag, a, b = line.split()
    assert tag == "bbox"
    lo, hi = (F.from_float(float.fromhex(t)) for t in (a, b))
    assert lo < hi
    boxes.append((lo, hi))
for (a, b), (c, d) in zip(boxes, [
    (".75689", ".75690"), (".48312", ".48313"), (".76304", ".76305"),
    (".16978", ".16979"), (".52413", ".52414"), ("-.03466", "-.03465")
]):
    assert F(c) < a < b < F(d)
s, t, v, lam, chi, eta = boxes
qlo, qhi = s[0]**2, s[1]**2
mulo, muhi = lam[0] * t[0]**2, lam[1] * t[1]**2
A, D, B = [endpoints("obstruction", name) for name in ("A0", "D0", "B0")]
h2 = D[1] * qhi / mulo
km2 = A[1] * muhi / qlo
k2 = km2 + 2 * (1-lam[0]) - 1
assert h2 < F("1.65") and km2 < F(".082") and k2 < F(".75")
assert F(".348") < B[0] < B[1] < F(".35")
print("PASS. The padded inputs imply all anchor moment bounds and S(0).")
# Two separate Cauchy–Schwarz applications give both sides of
# -.17 < E[K C] - chi <= 0.  No pointwise comparison of K to 1.
assert k2 * B[1] < chi[0]**2
assert km2 * B[1] < F(".17")**2
assert h2 * B[1] < F(".76")**2
assert h2 * k2 < (2 * F(".732") - B[1])**2
print("PASS. Both signs of the mixed coefficient and the H*, D+ and D- bounds hold.")
