#!/usr/bin/env python3
"""Simulate a toy ratePlacer example (stdlib only).

12 modern leaves on an ultrametric tree and three ancient lineages that share a known age
but attach to different branches (a taxonomically mixed sample). Short reads are sampled
from the ancient sequences with position-dependent sequencing error.

Usage: python3 simulate_example.py [OUTPUT_DIR]   (default: this script's directory)
"""
import math, os, random, sys

random.seed(7)
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
N_LEAF, L = 12, 5000
PI = [0.3, 0.2, 0.2, 0.3]
R = [1.0, 4.0, 1.0, 1.0, 4.0, 1.0]  # AC AG AT CG CT GT
ALPHA = 0.5
ANCIENT_AGE = 0.01
N_READS_PER_LINEAGE = 200
N_LINEAGES = 3
ERR_MID, ERR_END, END_BP = 0.01, 0.03, 5
B = "ACGT"

# GTR rate matrix normalised to one substitution per unit time (same as gfl)
pairs = {(0, 1): 0, (0, 2): 1, (0, 3): 2, (1, 2): 3, (1, 3): 4, (2, 3): 5}
Q = [[0.0] * 4 for _ in range(4)]
for (i, j), k in pairs.items():
    Q[i][j] = PI[j] * R[k]
    Q[j][i] = PI[i] * R[k]
norm = sum(PI[i] * Q[i][j] for i in range(4) for j in range(4) if i != j)
Q = [[q / norm for q in row] for row in Q]
for i in range(4):
    Q[i][i] = -sum(Q[i][j] for j in range(4) if j != i)

def evolve(seq, t, rates):
    out = list(seq)
    for s in range(len(out)):
        x, rem = out[s], t * rates[s]
        while True:
            q = -Q[x][x]
            w = random.expovariate(q)
            if w > rem:
                break
            rem -= w
            u, acc = random.random() * q, 0.0
            for j in range(4):
                if j != x:
                    acc += Q[x][j]
                    if u <= acc:
                        x = j
                        break
        out[s] = x
    return out

# Ultrametric tree by random pairwise merging (coalescent-like)
class Node:
    def __init__(self, label=None, kids=(), age=0.0):
        self.label, self.kids, self.age = label, list(kids), age

active = [Node(label=i + 1) for i in range(N_LEAF)]
t = 0.0
while len(active) > 1:
    k = len(active)
    t += random.expovariate(k * (k - 1) / 2) * 0.03
    a, b = random.sample(active, 2)
    active = [n for n in active if n is not a and n is not b] + [Node(kids=(a, b), age=t)]
root = active[0]

def newick(n, parent_age):
    bl = parent_age - n.age
    if not n.kids:
        return f"{n.label}:{bl:.10f}"
    return f"({newick(n.kids[0], n.age)},{newick(n.kids[1], n.age)}):{bl:.10f}"

tree_str = f"({newick(root.kids[0], root.age)},{newick(root.kids[1], root.age)});"

# ratePlacer node numbers (1-based, as in the assignment file):
# leaf label k -> k; internal node whose two children are separated by the c-th comma -> N_LEAF + c
counter = {"c": 0}
def number(n):
    if not n.kids:
        n.rp = n.label
        return
    number(n.kids[0])
    counter["c"] += 1
    n.rp = N_LEAF + counter["c"]
    number(n.kids[1])
number(root)

# Pick non-root branches whose span covers the ancient age comfortably
def nodes(n):
    yield n
    for k in n.kids:
        yield from nodes(k)
parents = {id(k): n for n in nodes(root) for k in n.kids}
cands = [n for n in nodes(root) if n is not root and parents[id(n)].age > ANCIENT_AGE * 3]
targets = sorted(cands, key=lambda n: n.rp)[:N_LINEAGES]
attach = {id(t): max(t.age, ANCIENT_AGE) + 0.5 * (parents[id(t)].age - max(t.age, ANCIENT_AGE))
          for t in targets}

# Simulate sequences down the tree, branching off an ancient lineage on each target branch
rates = [random.gammavariate(ALPHA, 1 / ALPHA) for _ in range(L)]
root_seq = random.choices(range(4), weights=PI, k=L)
leaf_seqs, ancient = {}, {}
def sim(n, seq):
    for k in n.kids:
        if id(k) in attach:
            a = attach[id(k)]
            mid = evolve(seq, n.age - a, rates)
            ancient[k.rp] = evolve(mid, a - ANCIENT_AGE, rates)
            s = evolve(mid, a - k.age, rates)
        else:
            s = evolve(seq, n.age - k.age, rates)
        if k.kids:
            sim(k, s)
        else:
            leaf_seqs[k.label] = s
sim(root, root_seq)

os.makedirs(os.path.join(OUT, "reference"), exist_ok=True)
with open(os.path.join(OUT, "reference", "0_reference.txt"), "w") as f:
    f.write(f"{N_LEAF} {L}\n")
    for i in range(1, N_LEAF + 1):
        f.write("".join(B[x] for x in leaf_seqs[i]) + "\n")
    f.write(tree_str + "\n")
with open(os.path.join(OUT, "reference", "0_parameter.txt"), "w") as f:
    f.write(f"{ALPHA}\n" + " ".join(map(str, PI)) + "\n" + " ".join(map(str, R)) + "\n")

# Reads with position-dependent sequencing error
assign, align, error = [], [], []
reads = [t.rp for t in targets for _ in range(N_READS_PER_LINEAGE)]
random.shuffle(reads)
for r, node in enumerate(reads):
    ln = random.randint(35, 70)
    st = random.randint(0, L - ln)
    read = []
    for p in range(ln):
        e = ERR_END if (p < END_BP or p >= ln - END_BP) else ERR_MID
        x = ancient[node][st + p]
        if random.random() < e:
            x = random.choice([b for b in range(4) if b != x])
        read.append(x)
        if e == ERR_END:
            ll = [math.log(1 - e) if b == x else math.log(e / 3) for b in range(4)]
            error.append(f"{r}\t{p}\t" + "\t".join(f"{v:.6f}" for v in ll))
    assign.append(f"0\t{node}")
    align.append(f"{ln}\t{st}\t" + "".join(B[x] for x in read))

with open(os.path.join(OUT, "sample.assign"), "w") as f:
    f.write(f"{len(reads)}\n" + "\n".join(assign) + "\n")
with open(os.path.join(OUT, "sample.align"), "w") as f:
    f.write(f"{len(reads)}\n" + "\n".join(align) + "\n")
with open(os.path.join(OUT, "sample.error"), "w") as f:
    f.write("\n".join(error) + "\n")

print(f"tree depth {root.age:.5f}; ancient age {ANCIENT_AGE}")
for t in targets:
    print(f"  lineage on branch above node {t.rp}: node age {t.age:.5f}, "
          f"parent age {parents[id(t)].age:.5f}, attaches at {attach[id(t)]:.5f}")
