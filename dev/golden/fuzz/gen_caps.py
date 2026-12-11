"""gen_caps.py ASM READS SEED W: sequences of tandem arrays and telomeres, and reads overhanging their ends, for tidk caps -w W."""
import random, sys
random.seed(int(sys.argv[3]))
asm, reads = sys.argv[1], sys.argv[2]
def rnd(n): return "".join(random.choices("ACGT", k=n))
def rc(s): return s[::-1].translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))
def mut(s, r):
    o = []
    for c in s:
        x = random.random()
        if x < r/3: o.append(random.choice("ACGT"))
        elif x < 2*r/3: pass
        elif x < r: o.append(c + random.choice("ACGT"))
        else: o.append(c)
    return "".join(o)
W = int(sys.argv[4])
units = [rnd(random.choice([2, 3, 5, 6, 7, 12, 25, 49, 50, 51, 64, 80, 171, 400])) for _ in range(6)] + ["TTAGG", "TTAGGG"]
chroms = []
for i in range(random.randint(2, 10)):
    L = random.choice([2*W, 3*W, 5*W + 7, 9*W])
    parts = []
    tot = 0
    while tot < L:
        if random.random() < 0.5:
            u = random.choice(units); c = random.randint(2, max(3, W // len(u)))
            p = mut(u * c, random.choice([0, 0.01, 0.05, 0.2]))
            if random.random() < 0.5: p = rc(p)
        else:
            p = rnd(random.randint(10, W))
        if random.random() < 0.05: p = "N" * random.randint(5, 300)
        parts.append(p); tot += len(p)
    s = "".join(parts)
    if random.random() < 0.3: s = s.lower()
    chroms.append((f"c{i}", s))
with open(asm, "w") as f:
    for n, s in chroms: f.write(f">{n}\n{s}\n")
with open(reads, "w") as f:
    k = 0
    for n, s in chroms:
        for side in (0, 1):
            for r in range(random.randint(0, 6)):
                u = random.choice(units)
                ext = mut(u * random.randint(0, 3 * W // len(u)), random.choice([0, 0.02, 0.1]))
                L = random.randint(W // 2, 3 * W)
                rd = ext + s[:L] if side == 0 else s[-L:] + ext
                if random.random() < 0.5: rd = rc(rd)
                if random.random() < 0.3: rd = rd.lower()
                elif random.random() < 0.3:
                    a = random.randint(0, len(rd)); rd = rd[:a] + rd[a:].lower()
                f.write(f">r{k}\n{rd}\n"); k += 1
