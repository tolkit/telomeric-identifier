"""gen_search.py OUT SEED: up to 4 short repetitive sequences; prints a motif and a window size for tidk search."""
import random, sys
random.seed(int(sys.argv[2]))
out = sys.argv[1]
alpha = random.choice(["AC", "ACGT", "A", "AT", "acGT", "ACGTN"])
recs = []
for i in range(random.randint(1, 4)):
    L = random.choice([0, 1, 5, 50, 300, 3000])
    base = "".join(random.choice(alpha) for _ in range(random.randint(1, 8)))
    s = "".join((base if random.random() < 0.8 else random.choice(alpha)) for _ in range(L // len(base) + 1))[:L]
    recs.append(s)
motif_base = "".join(random.choice(alpha.upper()) for _ in range(random.randint(1, 8)))
m = (motif_base * 20)[:random.choice([1, 2, 3, 5, 6, 7, 12, 30, 64, 65, 66, 70, 100])]
if random.random() < 0.3: m = m.lower()
with open(out, "w") as f:
    for i, s in enumerate(recs):
        f.write(f">r{i}\n{s}\n")
print(m, random.choice([1, 2, 3, 7, 10, 64, 100, 1000, 5000]))
