# %% [markdown]
# # Build the neuron network from real data
#
# Turns a genome-scale metabolic model (SBML) into the network format the viewer loads:
#
# - **Neurons** are pathways (the model's subsystems), linked by the metabolites that flow between them.
# - **Sub-neurons** are the genes and reactions inside each pathway, wired by the model's gene rules
#   (AND = every gene needed, OR = isozymes that cover for each other).
# - **Activity** comes from flux balance analysis: knock out each gene or reaction and measure growth.
# - **Held-out check** (optional): a piggyBac essentiality table is NOT used to build anything,
#   only to test whether the finished network ranks genes sensibly.
#
# Run it in Jupyter, Colab or VS Code (cells are split on `# %%`), or as `python build_network.py`.

# %%
# pip install cobra pandas numpy
import json, math, re
import numpy as np
import pandas as pd
import cobra
from cobra.flux_analysis import single_gene_deletion, single_reaction_deletion

# %% [markdown]
# ## 1. Settings

# %%
MODEL_PATH = "iAM_Pf480.xml"   # SBML file, e.g. from the BiGG Models page for iAM_Pf480 (or iPfa). "textbook" runs a built-in E. coli test model.
MIS_CSV    = None              # optional held-out table with columns: gene_id, mis   (piggyBac mutagenesis index, Zhang et al. 2018)
ID_MAP_CSV = None              # optional, if model gene IDs differ from the MIS table: columns model_id, table_id
OUT_JSON   = "plasmodium_network.json"
TITLE      = "Plasmodium falciparum"

MAX_RXNS   = 12     # reactions shown inside a pathway (the rest are lumped into one node)
MAX_GENES  = 14     # genes shown inside a pathway (the rest are lumped into one node)
ESS_T      = 0.2    # a step counts as essential if blocking it cuts growth by at least this fraction
MIS_T      = 0.5    # genes with MIS below this count as essential in the held-out check
K          = 10     # steepness of the neuron activation, same as the viewer

# %% [markdown]
# ## 2. Load the model and measure essentiality

# %%
def sig(x):
    return 1.0 / (1.0 + math.exp(-max(-60.0, min(60.0, x))))

model = cobra.io.load_model("textbook") if MODEL_PATH == "textbook" else cobra.io.read_sbml_model(MODEL_PATH)
wt = model.slim_optimize()
assert wt and wt > 1e-6, "The model has no growth under its default medium. Fix the medium before running."
print(f"{len(model.reactions)} reactions, {len(model.genes)} genes, {len(model.metabolites)} metabolites, wild-type growth {wt:.4f}")

def ratios(df):
    out = {}
    for ids, g in zip(df["ids"], df["growth"]):
        out[next(iter(ids))] = 0.0 if pd.isna(g) else max(0.0, float(g)) / wt
    return out

gene_ratio = ratios(single_gene_deletion(model))
rxn_ratio  = ratios(single_reaction_deletion(model))
gene_ess = {g: 1 - r for g, r in gene_ratio.items()}
rxn_ess  = {r: 1 - v for r, v in rxn_ratio.items()}
print(f"FBA-essential genes: {sum(v >= .5 for v in gene_ess.values())} of {len(gene_ess)}")

# %% [markdown]
# ## 3. Group reactions into pathways

# %%
boundary = {r.id for r in model.boundary}
objective = {r.id for r in model.reactions if r.objective_coefficient != 0}
core = [r for r in model.reactions if r.id not in boundary and r.id not in objective]

by_sub = {}
for r in core:
    by_sub.setdefault((r.subsystem or "").strip() or "Unassigned", []).append(r)

used = set()
def slug(name):
    base = "s_" + re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")[:28]
    s, i = base, 2
    while s in used:
        s, i = f"{base}_{i}", i + 1
    used.add(s)
    return s

sub_id = {name: slug(name) for name in by_sub}
print(f"{len(by_sub)} pathways")

# %% [markdown]
# ## 4. Sub-neurons: genes, reactions and the pathway output

# %%
mis = {}
if MIS_CSV:
    t = pd.read_csv(MIS_CSV)
    if ID_MAP_CSV:
        m = pd.read_csv(ID_MAP_CSV).set_index("model_id")["table_id"].to_dict()
    else:
        m = {}
    tab = dict(zip(t["gene_id"].astype(str), t["mis"].astype(float)))
    for g in model.genes:
        gid = m.get(g.id, g.id)
        if gid in tab:
            mis[g.id] = tab[gid]
    print(f"MIS values matched for {len(mis)} of {len(model.genes)} model genes")

def N(id, label, kind, role="", ins=None, thr=None, note=None, mul=False):
    o = {"id": id, "label": label, "kind": kind, "role": role}
    if ins: o["ins"] = [[a, round(w, 4)] for a, w in ins]
    if thr: o["thr"] = thr
    if mul: o["mul"] = True
    if note: o["note"] = note
    return o

def gpr_threshold(rxn):
    s = str(rxn.gpr)
    has_and, has_or = " and " in s, " or " in s
    if has_and and not has_or: return 0.95      # every gene needed
    if has_or and not has_and: return 0.35      # isozymes cover for each other
    return 0.7                                  # mixed rule

def build_sub(rxns):
    rxns = sorted(rxns, key=lambda r: -rxn_ess.get(r.id, 0))
    keep, rest = rxns[:MAX_RXNS], rxns[MAX_RXNS:]
    genes = {g.id for r in rxns for g in r.genes}
    keep_g = set(sorted(genes, key=lambda g: -gene_ess.get(g, 0))[:MAX_GENES])
    gmap = lambda g: ("g:" + g) if g in keep_g else "g:rest"

    nodes = []
    for g in sorted(keep_g, key=lambda g: -gene_ess.get(g, 0)):
        gn = model.genes.get_by_id(g)
        role = f"Removing it cuts growth to {gene_ratio.get(g, 1):.0%} (flux balance analysis)."
        if g in mis:
            role += f" piggyBac MIS {mis[g]:.2f}."
        nodes.append(N("g:" + g, gn.name or g, "site" if gene_ess.get(g, 0) >= .5 else "in", role))
    if genes - keep_g:
        nodes.append(N("g:rest", f"Other genes ({len(genes - keep_g)})", "in", "Genes in this pathway not shown individually."))

    def rxn_node(r):
        ins = [(gmap(g.id), 1.0) for g in r.genes]
        uniq = sorted({a for a, _ in ins})
        w = 1.0 / len(uniq) if uniq else 0
        e = rxn_ess.get(r.id, 0)
        return N("r:" + r.id, (r.name or r.id)[:38], "site" if e >= .5 else "mid",
                 f"Blocking this step cuts growth to {1 - e:.0%}. Gene rule: {str(r.gpr) or 'none (orphan reaction)'}",
                 [(a, w) for a in uniq] or None, gpr_threshold(r) if uniq else None)

    ess_nodes, back_nodes = [], []
    for r in keep:
        nd = rxn_node(r)
        nodes.append(nd)
        (ess_nodes if rxn_ess.get(r.id, 0) >= ESS_T else back_nodes).append(nd["id"])
    if rest:
        ug = sorted({gmap(g.id) for r in rest for g in r.genes})
        nodes.append(N("r:rest", f"Other steps ({len(rest)})", "mid", "Remaining reactions in this pathway.",
                       [(a, 1.0 / len(ug)) for a in ug] or None, 0.5 if ug else None))
        (ess_nodes if max(rxn_ess.get(r.id, 0) for r in rest) >= ESS_T else back_nodes).append("r:rest")

    ins = [(a, 1.0) for a in ess_nodes]
    if back_nodes:
        nodes.append(N("agg", "Non-essential steps", "mid", "Steps the pathway can lose without hurting growth.",
                       [(a, 1.0 / len(back_nodes)) for a in back_nodes], 0.2))
        ins.append(("agg", 1.0))
    return nodes, ins

subs, out_ins = {}, {}
for name, rxns in by_sub.items():
    nodes, ins = build_sub(rxns)
    nodes.append(N("out", name, "out", "All essential steps are needed. Backup steps are tolerated.", ins, None, mul=True))
    subs[sub_id[name]] = nodes

# %% [markdown]
# ## 5. Neurons: pathways linked by metabolite flow

# %%
count = {}
for r in core:
    for m in r.metabolites:
        count[m.id] = count.get(m.id, 0) + 1
currency = {m for m, _ in sorted(count.items(), key=lambda kv: -kv[1])[:10]}

def mets(r, sign):
    out = set()
    for m, c in r.metabolites.items():
        if m.id in currency: continue
        if (c > 0) == (sign > 0) or r.reversibility:
            out.add(m.id)
    return out

produces = {n: set().union(*[mets(r, +1) for r in rs]) for n, rs in by_sub.items()}
consumes = {n: set().union(*[mets(r, -1) for r in rs]) for n, rs in by_sub.items()}
nutrients = {m.id for ex in model.exchanges if ex.lower_bound < 0 for m in ex.metabolites}

sub_ess = {n: max(rxn_ess.get(r.id, 0) for r in rs) for n, rs in by_sub.items()}
links = {}
for a in by_sub:
    for b in by_sub:
        if a != b and sub_ess[a] >= ESS_T:       # only essential pathways pass signal on
            c = len(produces[a] & consumes[b])
            if c: links[(a, b)] = c

# depth = distance from pathways that take up nutrients
depth = {n: 0 for n in by_sub if consumes[n] & nutrients}
frontier = set(depth)
while frontier:
    nxt = set()
    for (a, b) in links:
        if a in frontier and b not in depth:
            depth[b] = depth[a] + 1
            nxt.add(b)
    frontier = nxt
for n in by_sub:
    depth.setdefault(n, 0)
top_depth = max(depth.values())

top = []
for n in sorted(by_sub, key=lambda n: (depth[n], n)):
    inc = [(a, c) for (a, b), c in links.items() if b == n and depth[a] < depth[n]]
    tot = sum(c for _, c in inc)
    ins = [(sub_id[a], c / tot) for a, c in inc] or None
    kind = "site" if sub_ess[n] >= .5 else ("in" if depth[n] == 0 else "mid")
    ng = len({g.id for r in by_sub[n] for g in r.genes})
    role = f"{len(by_sub[n])} reactions, {ng} genes. Strongest single block cuts growth to {1 - sub_ess[n]:.0%}."
    top.append({"id": sub_id[n], "label": n[:30], "layer": depth[n], "kind": kind,
                "role": role, **({"ins": [[a, round(w, 4)] for a, w in ins], "thr": 0.5} if ins else {})})

ess_paths = [sub_id[n] for n in by_sub if sub_ess[n] >= ESS_T]
top.append({"id": "growth", "label": "Growth", "layer": top_depth + 1, "kind": "out",
            "role": "Product of every essential pathway. All are needed.",
            "ins": [[a, 1.0] for a in ess_paths], "mul": True})

# the viewer evaluates nodes in list order, so keep it topological
top.sort(key=lambda n: n["layer"])

# %% [markdown]
# ## 6. Check the finished network against the data

# %%
def eval_net(nodes, inh):
    v = {}
    for n in nodes:
        if "ins" not in n:
            val = 1.0
        elif n.get("mul"):
            val = 1.0
            for a, _ in n["ins"]:
                val *= v[a]
        else:
            val = sig(K * (sum(w * v[a] for a, w in n["ins"]) - n.get("thr", 0.5)))
        v[n["id"]] = val * (1 - inh.get(n["id"], 0))
    return v

top_base = eval_net(top, {})
sub_base = {k: eval_net(v, {}) for k, v in subs.items()}

def predict_gene_ko(gid):
    node = "g:" + gid
    eff, hit = {}, False
    for sid, nodes in subs.items():
        if any(n["id"] == node for n in nodes):
            hit = True
            v = eval_net(nodes, {node: 1})
            f = max(0.0, min(1.0, v["out"] / sub_base[sid]["out"]))
            eff[sid] = 1 - f
    if not hit:
        return None
    v = eval_net(top, eff)
    return max(0.0, min(1.0, v["growth"] / top_base["growth"]))

def auroc(score_pos, score_neg):
    if not len(score_pos) or not len(score_neg): return float("nan")
    s = pd.Series(list(score_pos) + list(score_neg)).rank().values
    n1, n0 = len(score_pos), len(score_neg)
    return (s[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

pred = {g.id: predict_gene_ko(g.id) for g in model.genes}
pred = {g: p for g, p in pred.items() if p is not None}
print(f"network can score {len(pred)} of {len(model.genes)} genes individually")

report = {"genes_scored": len(pred)}
fba_pos = [1 - p for g, p in pred.items() if gene_ratio.get(g, 1) < .5]
fba_neg = [1 - p for g, p in pred.items() if gene_ratio.get(g, 1) >= .5]
report["auroc_vs_fba"] = round(auroc(fba_pos, fba_neg), 3)      # partly circular: the network was built from FBA
mp = [1 - p for g, p in pred.items() if g in mis and mis[g] < MIS_T]
mn = [1 - p for g, p in pred.items() if g in mis and mis[g] >= MIS_T]
if mis:
    report["auroc_vs_piggybac_heldout"] = round(auroc(mp, mn), 3)  # the independent test
    report["piggybac_genes_compared"] = len(mp) + len(mn)
print(report)

# %% [markdown]
# ## 7. Save for the viewer

# %%
meta = {"title": TITLE, "output_label": "growth", "source": MODEL_PATH, "validation": report,
        "note": "Built from flux balance analysis on the model's own gene rules. Not a prediction of drug effect in patients."}
with open(OUT_JSON, "w") as f:
    json.dump({"meta": meta, "top": top, "subs": subs}, f)
print(f"wrote {OUT_JSON}: {len(top)} pathway neurons, {sum(len(v) for v in subs.values())} sub-neurons")
# Open the viewer page and use "Load network file" to explore it.
