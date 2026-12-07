# Alignment quality check for the Daphnia COI alignment
# Inputs (same folder): COI_aligned.fasta (full MAFFT alignment), COI.treefile (IQ-TREE ML tree)
# Outputs: summary numbers printed to screen, COI_alignment_QC.pdf (alignment map + saturation plot)
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

TRIM_START, TRIM_END = 63, 702   # columns 64 to 702 (1-based), 639 bp used in RevBayes

def read_fasta(path):
    names, seqs = [], []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            names.append(line[1:]); seqs.append("")
        elif line:
            seqs[-1] += line.upper()
    return names, np.array([list(s) for s in seqs])

def site_counts(M):
    var = pi = const = 0
    for col in M.T:
        bases = [b for b in col if b in "ACGT"]
        counts = {b: bases.count(b) for b in set(bases)}
        if len(counts) <= 1:
            const += 1
            continue
        var += 1
        if sum(1 for c in counts.values() if c >= 2) >= 2:
            pi += 1
    return var, pi, const

def summary(M, label):
    gap = ~np.isin(M, list("ACGT"))
    per_seq = (~gap).sum(axis=1)
    var, pi, const = site_counts(M)
    gc = np.isin(M, ["G", "C"]).sum() / (~gap).sum()
    print(f"{label}: {M.shape[0]} sequences x {M.shape[1]} columns, gaps {gap.mean()*100:.1f}%, "
          f"bases per sequence {per_seq.min()}/{int(np.median(per_seq))}/{per_seq.max()} (min/median/max), "
          f"variable {var}, parsimony-informative {pi}, constant {const}, GC {gc*100:.1f}%")

def p_distance(M, cols):
    S, ok = M[:, cols], np.isin(M[:, cols], list("ACGT"))
    n = M.shape[0]; D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            m = ok[i] & ok[j]
            D[i, j] = D[j, i] = (S[i][m] != S[j][m]).mean()
    return D

# --- simple Newick reader, returns pairwise tree (patristic) distances between tips
def tree_distances(path, names):
    s = open(path).read().strip()
    parent, length, tips, stack = {}, {}, {}, []
    node_id, cur, i = 0, None, 0
    root = 0; node_id = 1; cur = root
    while i < len(s):
        c = s[i]
        if c == "(":
            new = node_id; node_id += 1; parent[new] = cur; cur = new; i += 1
        elif c == ",":
            cur = parent[cur]; new = node_id; node_id += 1; parent[new] = cur; cur = new; i += 1
        elif c == ")":
            cur = parent[cur]; i += 1
        elif c == ";":
            break
        else:
            m = re.match(r"([^:,();]*)(?::([0-9.eE+-]+))?", s[i:])
            label, bl = m.group(1), m.group(2)
            if label and label in names: tips[label] = cur
            if bl: length[cur] = float(bl)
            i += len(m.group(0))
    def path_to_root(n):
        out, d = {n: 0.0}, 0.0
        while n in parent:
            d += length.get(n, 0.0); n = parent[n]; out[n] = d
        return out
    paths = {nm: path_to_root(tips[nm]) for nm in names}
    k = len(names); D = np.zeros((k, k))
    for a in range(k):
        for b in range(a + 1, k):
            pa, pb = paths[names[a]], paths[names[b]]
            D[a, b] = D[b, a] = min(pa[x] + pb[x] for x in pa if x in pb)
    return D

names, A = read_fasta("COI_aligned.fasta")
T = A[:, TRIM_START:TRIM_END]
summary(A, "Full alignment")
summary(T, "Trimmed alignment")

pos12 = [k for k in range(T.shape[1]) if k % 3 != 2]
pos3 = [k for k in range(T.shape[1]) if k % 3 == 2]
P_all, P12, P3 = p_distance(T, list(range(T.shape[1]))), p_distance(T, pos12), p_distance(T, pos3)
iu = np.triu_indices(len(names), 1)
print(f"Mean p-distance (trimmed): all {P_all[iu].mean():.3f}, 1st+2nd {P12[iu].mean():.3f}, 3rd {P3[iu].mean():.3f}")
for a, b in zip(*iu):
    if P_all[a, b] == 0: print("Identical sequences:", names[a], names[b])

TD = tree_distances("COI.treefile", names)

# --- figure
fig = plt.figure(figsize=(11, 4.6))
ax = fig.add_axes([0.05, 0.12, 0.5, 0.76])
code = {"A": 0, "C": 1, "G": 2, "T": 3}
M = np.full(A.shape, 4)
for b, v in code.items(): M[A == b] = v
order = np.argsort([-(A[i] != "-").sum() for i in range(len(names))], kind="stable")
cols = ["#e7298a", "#7570b3", "#1b9e77", "#d95f02", "#f2f2f2"]
ax.imshow(M[order], aspect="auto", cmap=ListedColormap(cols), interpolation="nearest")
ax.axvline(TRIM_START - 0.5, color="k", lw=1.2); ax.axvline(TRIM_END - 0.5, color="k", lw=1.2)
ax.text(1120, 45, "Black lines mark the\ntrimmed region used\nin RevBayes (columns\n64 to 702, 639 bp)", ha="center", va="center", fontsize=9)
ax.set_xlabel("Alignment column"); ax.set_ylabel("80 sequences (sorted by length)"); ax.set_yticks([])
ax.set_title("A. COI alignment, 80 sequences x 1,537 columns", fontsize=11, loc="left")
ax.legend(handles=[Patch(color=c, label=l) for c, l in zip(cols, ["A", "C", "G", "T", "gap"])], ncol=5, fontsize=8, loc="lower right")
bx = fig.add_axes([0.63, 0.12, 0.35, 0.76])
bx.scatter(TD[iu], P3[iu], s=4, alpha=0.35, color="#e7298a", label="3rd positions")
bx.scatter(TD[iu], P12[iu], s=4, alpha=0.35, color="#7570b3", label="1st + 2nd positions")
bx.set_xlabel("ML tree distance (substitutions/site)"); bx.set_ylabel("Uncorrected p-distance")
bx.set_title("B. Saturation check (trimmed alignment)", fontsize=11, loc="left")
bx.legend(fontsize=8, markerscale=3, loc="center right"); bx.set_ylim(0, 0.72)
for sp in ("top", "right"): bx.spines[sp].set_visible(False)
fig.savefig("COI_alignment_QC.pdf")
