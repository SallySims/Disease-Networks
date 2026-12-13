#!/usr/bin/env python3
"""
Turn a disease network table (CSV) into the JSON file the viewer loads.

    python template_to_json.py my_disease.csv my_disease.json

One table describes the whole network. Columns:

  parent   blank = a top-level neuron. Otherwise the id of the top-level neuron this row sits inside
           (a sub-neuron). Use parent=_meta for title and notes (see below).
  id       short unique name within its level, no spaces (e.g. rt, entry, g41)
  label    text shown on the plot
  kind     in    = starting material or host factor (always on)
           site  = a target you can block (listed in the ranking, drawn amber)
           mid   = a step or process
           fn    = a higher-level function (top level only)
           out   = the result (exactly one per level)
  layer    top level only, optional: ring number, 0 = outermost. Leave blank to auto-place.
  role     one sentence shown when the node is selected
  inputs   what feeds this node: "a:0.7;b:0.3" (weights are rescaled to sum to 1) or "a;b" for equal weights
  thr      optional threshold 0-1. The node switches on once its weighted inputs pass it.
           High (0.8) = every input needed. Low (0.4) = backup routes tolerated. Default 0.5.
  note     top level: a known inhibitor (shown as "Known inhibitor: ...").
           sub level: a short note shown when the part is selected.
  mul      yes = the node is the product of its inputs (all needed). Default for an out node with no thr.

Meta rows (parent=_meta): put the key in `id` and the value in `label`.
  title, output_label (e.g. "viral load", "bacterial growth"), source, note

Every row's inputs must appear earlier in the same level or at least be defined somewhere in it;
the script sorts them and rejects loops.
"""
import csv, json, math, sys

KINDS = {"in", "site", "mid", "fn", "out"}
K = 10


def sig(x):
    return 1.0 / (1.0 + math.exp(-max(-60.0, min(60.0, x))))


def parse_inputs(s, where):
    out = []
    for part in [p.strip() for p in (s or "").split(";") if p.strip()]:
        if ":" in part:
            a, w = part.split(":", 1)
            try:
                out.append((a.strip(), float(w)))
            except ValueError:
                raise SystemExit(f"{where}: weight '{w}' is not a number")
        else:
            out.append((part, 1.0))
    return out


def load_rows(path):
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as f:
        for i, r in enumerate(csv.DictReader(f), start=2):
            r = {k.strip(): (v or "").strip() for k, v in r.items() if k}
            if not r.get("id") or r["id"].startswith("#"):
                continue
            r["_line"] = i
            rows.append(r)
    return rows


def order_level(rows, level_name, is_top):
    """Validate one level and return its nodes in a safe evaluation order."""
    ids = {}
    for r in rows:
        w = f"{level_name}, line {r['_line']} ({r['id']})"
        if r["id"] in ids:
            raise SystemExit(f"{w}: id used twice")
        if r.get("kind") not in KINDS:
            raise SystemExit(f"{w}: kind must be one of {sorted(KINDS)}")
        ids[r["id"]] = r
    outs = [r for r in rows if r["kind"] == "out"]
    if len(outs) != 1:
        raise SystemExit(f"{level_name}: needs exactly one 'out' node, found {len(outs)}")

    ins = {}
    for r in rows:
        w = f"{level_name}, line {r['_line']} ({r['id']})"
        lst = parse_inputs(r.get("inputs"), w)
        for a, _ in lst:
            if a not in ids:
                raise SystemExit(f"{w}: input '{a}' does not exist at this level")
            if a == r["id"]:
                raise SystemExit(f"{w}: a node cannot feed itself")
        ins[r["id"]] = lst

    # stable topological sort
    placed, order, pending = set(), [], list(rows)
    while pending:
        progress = False
        for r in list(pending):
            if all(a in placed for a, _ in ins[r["id"]]):
                order.append(r)
                placed.add(r["id"])
                pending.remove(r)
                progress = True
        if not progress:
            raise SystemExit(f"{level_name}: loop among {[r['id'] for r in pending]}")

    # layers (top level): explicit if given, else one deeper than the deepest input
    layer = {}
    if is_top:
        for r in order:
            if r.get("layer", "") != "":
                layer[r["id"]] = int(r["layer"])
            elif ins[r["id"]]:
                layer[r["id"]] = 1 + max(layer[a] for a, _ in ins[r["id"]])
            else:
                layer[r["id"]] = 0
        out = outs[0]
        if out.get("layer", "") == "":
            layer[out["id"]] = max(v for k, v in layer.items() if k != out["id"]) + 1
        # final order: inputs always before the nodes they feed, otherwise inner rings first
        index = {r["id"]: i for i, r in enumerate(rows)}
        seen, fixed, remaining = set(), [], list(rows)
        while remaining:
            ready = [r for r in remaining if all(a in seen for a, _ in ins[r["id"]])]
            r = min(ready, key=lambda r: (layer[r["id"]], index[r["id"]]))
            fixed.append(r); seen.add(r["id"]); remaining.remove(r)
        order = fixed

    # dead ends: nodes with no path to the output
    feeds = {a: set() for a in ids}
    for b, lst in ins.items():
        for a, _ in lst:
            feeds[a].add(b)
    reach, stack = set(), [outs[0]["id"]]
    back = {b: [a for a, _ in lst] for b, lst in ins.items()}
    while stack:
        n = stack.pop()
        if n in reach:
            continue
        reach.add(n)
        stack.extend(back[n])
    dead = [i for i in ids if i not in reach]
    if dead:
        print(f"  note: {level_name}: {dead} have no path to the result, so blocking them changes nothing")

    nodes = []
    for r in order:
        lst = ins[r["id"]]
        mul = r.get("mul", "").lower() in ("yes", "y", "true", "1") or (
            r["kind"] == "out" and r.get("thr", "") == "" and len(lst) > 0)
        node = {"id": r["id"], "label": r.get("label") or r["id"], "kind": r["kind"], "role": r.get("role", "")}
        if is_top:
            node["layer"] = layer[r["id"]]
            if r.get("note"):
                node["drug"] = r["note"]
        elif r.get("note"):
            node["note"] = r["note"]
        if lst:
            if mul:
                node["ins"] = [[a, 1.0] for a, _ in lst]
                node["mul"] = True
            else:
                tot = sum(w for _, w in lst)
                if tot <= 0:
                    raise SystemExit(f"{level_name}: weights on {r['id']} sum to zero")
                node["ins"] = [[a, round(w / tot, 4)] for a, w in lst]
                node["thr"] = float(r["thr"]) if r.get("thr", "") != "" else 0.5
        nodes.append(node)
    return nodes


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


def report(top, subs):
    out_id = top[-1]["id"] if top[-1]["kind"] == "out" else [n for n in top if n["kind"] == "out"][0]["id"]
    base = eval_net(top, {})
    print(f"\nSanity check (result = '{out_id}', untreated = 100%)")
    if base[out_id] < 0.5:
        print(f"  WARNING: the untreated result is only {base[out_id]:.2f}. Thresholds are probably too high.")
    rows = []
    for n in top:
        if n["kind"] == "site":
            r = eval_net(top, {n["id"]: 1})[out_id] / base[out_id]
            rows.append((r, f"block {n['label']}"))
    for parent, nodes in subs.items():
        sbase = eval_net(nodes, {})
        sout = nodes[-1]["id"] if nodes[-1]["kind"] == "out" else [x for x in nodes if x["kind"] == "out"][0]["id"]
        for n in nodes:
            if n["kind"] == "site":
                f = min(1.0, eval_net(nodes, {n["id"]: 1})[sout] / sbase[sout])
                r = eval_net(top, {parent: 1 - f})[out_id] / base[out_id]
                rows.append((r, f"block {n['label']} (inside {parent})"))
    for r, name in sorted(rows):
        print(f"  {r:5.0%}  {name}")
    if not rows:
        print("  no 'site' nodes yet. Mark the targets you want to be able to block.")


def main():
    if len(sys.argv) != 3 or sys.argv[1] in ("-h", "--help"):
        print(__doc__)
        raise SystemExit(0 if len(sys.argv) == 2 else 1)
    rows = load_rows(sys.argv[1])
    meta, top_rows, sub_rows = {}, [], {}
    for r in rows:
        p = r.get("parent", "")
        if p == "_meta":
            meta[r["id"]] = r.get("label", "")
        elif p == "":
            top_rows.append(r)
        else:
            sub_rows.setdefault(p, []).append(r)
    top_ids = {r["id"] for r in top_rows}
    for p in sub_rows:
        if p not in top_ids:
            raise SystemExit(f"parent '{p}' is not a top-level id")
    top = order_level(top_rows, "top level", True)
    subs = {p: order_level(rs, f"inside {p}", False) for p, rs in sub_rows.items()}
    meta.setdefault("title", "Untitled network")
    meta.setdefault("output_label", "output")
    meta.setdefault("note", "Hand-built network. The links and weights are not fitted to data.")
    with open(sys.argv[2], "w", encoding="utf-8") as f:
        json.dump({"meta": meta, "top": top, "subs": subs}, f, ensure_ascii=False)
    print(f"wrote {sys.argv[2]}: {len(top)} neurons, {sum(len(v) for v in subs.values())} sub-neurons in {len(subs)} inner views")
    report(top, subs)


if __name__ == "__main__":
    main()
