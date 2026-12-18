"""gen_ends.py OUT SEED: up to 6 sequences with noisy telomeres at either end, padding and soft-masking; prints three units for tidk ends."""
import random, sys
random.seed(int(sys.argv[2]))
out = sys.argv[1]
def rnd(n): return "".join(random.choices("ACGT", k=n))
def rc(s): return s[::-1].translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))
def mut(s, r):
    o = []
    for c in s:
        x = random.random()
        if x < r/3: o.append(random.choice("ACGTN"))
        elif x < 2*r/3: pass
        elif x < r: o.append(c + random.choice("ACGT"))
        else: o.append(c)
    return "".join(o)
units = ["TTAGG", "TTAGGG", "TTTAGGG", "AATT", "ACGT", "A", "AC", "AAC", "TTAGGTTAGGCCATTAGG", "CCCTAAACCCTAAACCCTAAAG", "GATC", "TTGGGG"]
u = random.choice(units)
r = random.randint(0, len(u) - 1); u2 = u[r:] + u[:r]
with open(out, "w") as f:
    for i in range(random.randint(1, 6)):
        L = random.choice([0, 10, 500, 3000, 12000])
        rate = random.choice([0, 0.01, 0.05, 0.15])
        left = rc(mut(u2 * random.randint(0, 200), rate))
        right = mut((u2 if random.random() < 0.5 else rc(u2)) * random.randint(0, 200), rate)
        mid = rnd(L)
        pad1 = rnd(random.choice([0, 0, 50, 800]))
        s = pad1 + left + mid + right + rnd(random.choice([0, 0, 30, 1500]))
        if random.random() < 0.3: s = s.lower()
        elif random.random() < 0.3:
            a = random.randint(0, len(s)); s = s[:a] + s[a:].lower()
        f.write(f">s{i}\n{s}\n")
print(u, rc(u2), random.choice(units))
