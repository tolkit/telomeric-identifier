"""gen_explore.py OUT SEED [N]: N (default 12) sequences with noisy telomeres of several units, N runs, soft-masking and mixed line widths."""
import random, zlib, struct, gzip, sys, os
random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
out = sys.argv[1]
def rnd(n, alpha="ACGT"):
    return "".join(random.choice(alpha) for _ in range(n))
def mutate(s, rate):
    o = []
    for c in s:
        r = random.random()
        if r < rate/3: o.append(random.choice("ACGT"))
        elif r < 2*rate/3: pass
        elif r < rate: o.append(c); o.append(random.choice("ACGT"))
        else: o.append(c)
    return "".join(o)
def telo(unit, copies, rate):
    return mutate(unit * copies, rate)
def rc(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))
recs = []
units = ["TTAGGG", "TTTAGGG", "TTAGG", "TCAGG", "TTGGGG", "AAATTT", "TTAGGGTTAGGC"]
for i in range(int(sys.argv[3]) if len(sys.argv) > 3 else 12):
    u = random.choice(units)
    L = random.choice([0, 3, 7, 30, 200, 2000, 20000, 60000])
    left = rc(telo(u, random.randint(0, 400), random.choice([0, 0.02, 0.1])))
    right = telo(u, random.randint(0, 400), random.choice([0, 0.02, 0.1]))
    mid = rnd(L)
    if random.random() < 0.3: mid = mid[:L//2] + "N"*random.randint(0,500) + mid[L//2:]
    s = left + mid + right
    if random.random() < 0.4:
        s = "".join(c.lower() if random.random() < 0.3 else c for c in s)
    if random.random() < 0.2:
        a = random.randint(0, len(s)); s = s[:a] + s[a:].lower()
    w = random.choice([60, 80, 1000000])
    hdr = random.choice([f"chr{i}", f"chr{i} desc here", f"scaf_{i}\tx", f"chr{i}"])
    recs.append((hdr, s, w))
with open(out, "w") as f:
    for h, s, w in recs:
        f.write(">" + h + "\n")
        for j in range(0, len(s), w):
            f.write(s[j:j+w] + "\n")
